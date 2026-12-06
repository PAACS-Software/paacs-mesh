// PAACS Mesh
// SPDX-License-Identifier: MPL-2.0
#include "OcctPadGrid.hpp"
#include "OcctPadContact.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>

namespace paacs::geo::detail {
namespace {
using Reason = NativeCadMeshReason;
using Id = std::uint32_t;
using Edge = std::pair<Id, Id>;
using Polygon = std::vector<Id>;
constexpr Reason invalid = Reason::UnresolvedBodyInterface;

void require(bool condition, Reason reason) {
    if (!condition) throw reason;
}

struct Budget {
    const NativeCadMeshOptions& options;
    std::uint64_t remaining, used = 0;
    void tick(std::uint64_t amount = 1) {
        require(amount <= remaining - used, Reason::BudgetExceeded);
        used += amount;
        if (options.geometry.cancellation && options.geometry.cancellation->load(std::memory_order_relaxed))
            throw Reason::Cancelled;
    }
};

struct Point {
    Vec2 uv;
    unsigned sides; // four successive bits for the original CAD sides of each prism
};
struct Region {
    Polygon boundary;
    unsigned halfPlanes; // positive (interior) side of each line applied so far
};
struct Quad {
    std::array<Id,4> nodes;
    unsigned owners; // bit i if this face belongs to body i
};

double cross(Vec2 a, Vec2 b) { return a.u*b.v - a.v*b.u; }

Id addPoint(std::vector<Point>& points, Vec2 uv, unsigned sides) {
    require(std::isfinite(uv.u) && std::isfinite(uv.v), invalid);
    require(points.size() < std::numeric_limits<Id>::max(), Reason::BudgetExceeded);
    const auto id = static_cast<Id>(points.size());
    points.push_back({uv, sides});
    return id;
}

// Split the complete subdivision at once. Both regions sharing a crossed edge
// receive the same intersection ID, even if they traverse the edge in reverse.
void splitRegions(std::vector<Point>& points, std::vector<Region>& regions,
                  Vec2 start, Vec2 end, unsigned bit, double roundoff, Budget& budget) {
    const Vec2 edge = end-start;
    const double length = edge.norm();
    require(length > roundoff, invalid);
    const Vec2 tangent = edge*(1./length);
    std::vector<double> offsets;
    offsets.reserve(points.size());
    for (auto& point : points) {
        const double offset = cross(tangent, point.uv-start);
        if (std::abs(offset) <= roundoff) point.sides |= bit;
        offsets.push_back(point.sides & bit ? 0. : offset);
    }
    std::map<Edge,Id> intersections;
    std::vector<Region> result;
    for (const auto& region : regions) {
        budget.tick(region.boundary.size());
        Polygon left, right;
        for (std::size_t i = 0; i < region.boundary.size(); ++i) {
            const Id a = region.boundary[i], b = region.boundary[(i+1)%region.boundary.size()];
            const double da = offsets[a], db = offsets[b];
            if (da >= 0) left.push_back(a);
            if (da <= 0) right.push_back(a);
            if ((da > 0 && db < 0) || (da < 0 && db > 0)) {
                auto [it, inserted] = intersections.try_emplace(std::minmax(a,b), 0);
                if (inserted) {
                    const Vec2 p = points[a].uv + (points[b].uv - points[a].uv)*(da/(da-db));
                    it->second = addPoint(points, p, (points[a].sides & points[b].sides) | bit);
                }
                left.push_back(it->second);
                right.push_back(it->second);
            }
        }
        if (left.size() >= 3) result.push_back({std::move(left), region.halfPlanes | bit});
        if (right.size() >= 3) result.push_back({std::move(right), region.halfPlanes});
    }
    regions.swap(result);
}

std::vector<Region> arrange(std::span<const OcctPadRectangle> bodies, std::vector<Point>& points, Budget& budget) {
    // Eight or twelve lines produce at most 37 or 79 regions before empty
    // regions and the enclosing frame are removed.
    const unsigned scratch = bodies.size() == 2 ? 32*1024 : 128*1024;
    require(budget.options.maximumPrimitiveWorkingBytes >= scratch, Reason::BudgetExceeded);
    Vec2 lo = bodies.front().corners[0], hi = lo;
    for (const auto& body : bodies)
        for (const auto& p : body.corners) {
            lo.u = std::min(lo.u,p.u); lo.v = std::min(lo.v,p.v);
            hi.u = std::max(hi.u,p.u); hi.v = std::max(hi.v,p.v);
        }
    const double span = std::max(hi.u-lo.u, hi.v-lo.v);
    require(span > 0 && std::isfinite(span), invalid);
    const Vec2 margin{span,span};
    lo = lo-margin; hi = hi+margin;
    addPoint(points,lo,0); addPoint(points,{hi.u,lo.v},0);
    addPoint(points,hi,0); addPoint(points,{lo.u,hi.v},0);
    std::vector<Region> regions{{{0,1,2,3},0}};
    const double scale = std::max({std::abs(lo.u),std::abs(lo.v),std::abs(hi.u),std::abs(hi.v)});
    const double roundoff = 32*std::numeric_limits<double>::epsilon()*scale;
    for (unsigned body = 0; body < bodies.size(); ++body) {
        const auto& corners = bodies[body].corners;
        for (unsigned side = 0; side < 4; ++side)
            splitRegions(points, regions, corners[side], corners[(side+1)%4],
                         1U << (4*body+side), roundoff, budget);
    }
    return regions;
}

Id midpoint(std::vector<Point>& points, std::map<Edge,Id>& midpoints, Id a, Id b) {
    auto [it, inserted] = midpoints.try_emplace(std::minmax(a,b), 0);
    if (inserted) {
        const Vec2 x = points[a].uv, y = points[b].uv;
        it->second = addPoint(points, {std::midpoint(x.u,y.u), std::midpoint(x.v,y.v)},
                              points[a].sides & points[b].sides);
    }
    return it->second;
}

template<class P>
void quadrantFan(const P& polygon, unsigned owners, std::vector<Point>& points,
                 std::map<Edge,Id>& midpoints, std::vector<Quad>& out) {
    Vec2 sum{};
    for (Id id : polygon) sum = sum + points[id].uv;
    const Id center = addPoint(points, sum*(1./polygon.size()), 0);
    Id previous = midpoint(points, midpoints, polygon.back(), polygon.front());
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const Id a = polygon[i], b = polygon[(i+1)%polygon.size()];
        const Id next = midpoint(points, midpoints, a, b);
        out.push_back({{a,next,center,previous}, owners});
        previous = next;
    }
}

std::uint32_t divisions(double length, double target, double roundoff) {
    const double ratio = length/target, nearest = std::round(ratio);
    const double uncertainty = std::min(roundoff,1e-8*target);
    const double count = nearest >= 1 && std::abs(length-nearest*target) <= uncertainty
        ? nearest : std::ceil(ratio);
    require(count >= 1 && count <= 1'000'000, Reason::BudgetExceeded);
    return static_cast<std::uint32_t>(count);
}

struct PatchEdge {
    Id a, b, parent;
    std::uint32_t count;
    Id firstInterior = 0;
    Id station(Id start, std::uint32_t i) const {
        if (start != a) i = count-i;
        if (i == 0) return a;
        return i == count ? b : firstInterior+(i-1);
    }
};

Id family(std::vector<PatchEdge>& edges, Id i) {
    while (edges[i].parent != i) {
        edges[i].parent = edges[edges[i].parent].parent;
        i = edges[i].parent;
    }
    return i;
}

Vec2 interpolate(Vec2 a, Vec2 b, double fraction) {
    return {std::lerp(a.u,b.u,fraction), std::lerp(a.v,b.v,fraction)};
}

// Opposite edges of a bilinear quad require equal division counts. Propagate
// the larger request only through those edges, including across shared quads.
// All stations on an edge have one ID regardless of the side visiting it.
void refine(std::vector<Point>& points, std::vector<Quad>& quads, double roundoff, Budget& budget) {
    std::map<Edge,Id> edgeIds;
    std::vector<PatchEdge> edges;
    std::vector<std::array<Id,4>> patchEdges;
    const auto& limits = budget.options.geometry;
    for (const auto& q : quads) {
        budget.tick(4);
        auto& sides = patchEdges.emplace_back();
        for (unsigned i = 0; i < 4; ++i) {
            const Edge key = std::minmax(q.nodes[i],q.nodes[(i+1)%4]);
            auto [it, inserted] = edgeIds.try_emplace(key,static_cast<Id>(edges.size()));
            const Id edge = sides[i] = it->second;
            if (inserted) {
                const double length = (points[key.first].uv-points[key.second].uv).norm();
                edges.push_back({key.first,key.second,edge,divisions(length,limits.targetSize,roundoff)});
            }
        }
        for (unsigned i = 0; i < 2; ++i) {
            const Id a = family(edges,sides[i]), b = family(edges,sides[i+2]);
            edges[b].parent = a;
            edges[a].count = std::max(edges[a].count, edges[b].count);
        }
    }
    std::uint64_t totalPoints = points.size(), totalQuads = 0;
    for (Id i = 0; i < edges.size(); ++i) {
        edges[i].count = edges[family(edges,i)].count;
        totalPoints += edges[i].count-1;
    }
    for (const auto& sides : patchEdges) {
        const std::uint64_t nx = edges[sides[0]].count, ny = edges[sides[1]].count;
        totalQuads += nx*ny;
        totalPoints += (nx-1)*(ny-1);
    }
    if (totalQuads == quads.size()) return;
    require(totalPoints <= std::numeric_limits<Id>::max() && totalQuads <= limits.maximumCells &&
            totalPoints+totalQuads <= budget.remaining-budget.used, Reason::BudgetExceeded);
    // Scratch includes the old point storage during reserve and the base
    // patches and edge table, which remain live until the fine sheet is ready.
    const std::uint64_t scratch = (totalPoints+points.capacity())*sizeof(Point) +
        (totalQuads+quads.capacity())*sizeof(Quad) + edges.capacity()*sizeof(PatchEdge) +
        patchEdges.capacity()*sizeof(std::array<Id,4>) + edgeIds.size()*(sizeof(std::pair<const Edge,Id>)+5*sizeof(void*));
    require(scratch <= budget.options.maximumPrimitiveWorkingBytes, Reason::BudgetExceeded);
    points.reserve(static_cast<std::size_t>(totalPoints));
    std::vector<Quad> finer;
    finer.reserve(static_cast<std::size_t>(totalQuads));
    for (auto& edge : edges) {
        edge.firstInterior = static_cast<Id>(points.size());
        const Point a = points[edge.a], b = points[edge.b];
        for (std::uint32_t i = 1; i < edge.count; ++i) {
            budget.tick();
            addPoint(points,interpolate(a.uv,b.uv,static_cast<double>(i)/edge.count),a.sides & b.sides);
        }
    }
    for (std::size_t f = 0; f < quads.size(); ++f) {
        const auto& q = quads[f];
        const auto& sides = patchEdges[f];
        const auto& bottom = edges[sides[0]], &right = edges[sides[1]];
        const auto& top = edges[sides[2]], &left = edges[sides[3]];
        const auto nx = bottom.count, ny = left.count;
        const Id firstInterior = static_cast<Id>(points.size());
        for (std::uint32_t j = 1; j < ny; ++j) {
            const Vec2 a = points[left.station(q.nodes[0],j)].uv;
            const Vec2 b = points[right.station(q.nodes[1],j)].uv;
            for (std::uint32_t i = 1; i < nx; ++i) {
                budget.tick();
                addPoint(points,interpolate(a,b,static_cast<double>(i)/nx),0);
            }
        }
        auto station = [&](std::uint32_t i, std::uint32_t j) {
            if (j == 0) return bottom.station(q.nodes[0],i);
            if (j == ny) return top.station(q.nodes[3],i);
            if (i == 0) return left.station(q.nodes[0],j);
            if (i == nx) return right.station(q.nodes[1],j);
            return firstInterior+(j-1)*(nx-1)+(i-1);
        };
        for (std::uint32_t j = 0; j < ny; ++j) {
            for (std::uint32_t i = 0; i < nx; ++i) {
                budget.tick();
                finer.push_back({{station(i,j),station(i+1,j),station(i+1,j+1),station(i,j+1)},q.owners});
            }
        }
    }
    quads.swap(finer);
}

// Rank a straight Hex8 column by its worst sub-tetrahedron mean ratio, using
// the same 0-2 cap diagonal as analyzeMixedMeshQuality. For either triangle
// of the cap, all three tetrahedra have volume twiceArea * dz / 6. Only
// their sums of squared edge lengths differ. A monotone power of the ratio
// suffices here. The emitted mesh still goes through the native quality audit.
double columnScore(std::array<Vec2,4> p, double dz) {
    const auto square = [](Vec2 v) { return v.u*v.u + v.v*v.v; };
    std::array<Vec2,4> edges;
    for (unsigned i = 0; i < 4; ++i) edges[i] = p[(i+1)%4] - p[i];
    for (unsigned i = 0; i < 4; ++i)
        if (!(cross(edges[i],edges[(i+1)%4]) > 0)) return 0;
    const Vec2 diagonal = p[2]-p[0];
    const double ac = square(diagonal), h = dz*dz;
    const auto triangle = [&](Vec2 ab, Vec2 bc) {
        const double u = square(ab), v = square(bc);
        const double worst = 2*(u+v+ac) + std::max(3*h-std::min(u,v),4*h-ac);
        return (std::abs(cross(ab,bc))/worst) * (dz/std::sqrt(worst));
    };
    return std::min(triangle(edges[0],edges[1]),triangle(edges[2],edges[3]));
}

// Relax the shared cap mesh, before any body is extruded. An extended cut
// outside its owner's rectangle is free to move. A true CAD-side node may
// move only between its two neighbours on that side; corners and boundary
// intersections retain their coordinates. Synchronous updates avoid position
// differences between the two copies of a contact patch or input order bias.
void smoothSheet(std::span<const OcctPadRectangle> bodies, const std::vector<Quad>& quads,
                 double roundoff, std::vector<Point>& points, Budget& budget) {
    struct Stencil { Vec2 sum{}; unsigned sides = 0, weight = 0; };
    const auto n = points.size(), q = quads.size();
    const std::uint64_t memory = points.capacity()*sizeof(Point) + quads.capacity()*sizeof(Quad) +
                                 n*(sizeof(Stencil)+sizeof(Vec2));
    const std::uint64_t passWork = 3*n + 12*q;
    // Smoothing is optional. Keep the bulk of a bounded work request for
    // extrusion and the caller's interface and volume checks.
    const auto passes = std::min<std::uint64_t>(48,(budget.remaining-budget.used)/4/passWork);
    if (passes == 0 || memory > budget.options.maximumPrimitiveWorkingBytes) return;

    std::array<unsigned,8> ownerSides{};
    std::array<double,3> dz{};
    for (unsigned owner = 0; owner < bodies.size(); ++owner) {
        const double thickness = bodies[owner].z[1]-bodies[owner].z[0];
        dz[owner] = thickness / divisions(thickness,budget.options.geometry.targetSize,roundoff);
        for (unsigned mask = 0; mask < ownerSides.size(); ++mask)
            if (mask & (1U<<owner)) ownerSides[mask] |= 15U << (4*owner);
    }
    std::vector<Stencil> stencil(n);
    std::vector<Vec2> current(n);
    budget.tick(n + 4*q);
    for (std::size_t i = 0; i < n; ++i) current[i] = points[i].uv;
    for (const auto& quad : quads)
        for (Id v : quad.nodes) stencil[v].sides |= points[v].sides & ownerSides[quad.owners];
    auto score = [&]() {
        double minimum = std::numeric_limits<double>::infinity();
        for (const auto& quad : quads) {
            const auto& ids = quad.nodes;
            const std::array<Vec2,4> p{current[ids[0]],current[ids[1]],current[ids[2]],current[ids[3]]};
            for (unsigned owner = 0; owner < bodies.size(); ++owner)
                if (quad.owners & (1U<<owner)) {
                    const double quality = columnScore(p,dz[owner]);
                    if (!(quality > 0) || !std::isfinite(quality)) return 0.;
                    minimum = std::min(minimum,quality);
                }
        }
        return minimum;
    };
    budget.tick(3*q);
    double best = score();
    if (best == 0) return;
    for (std::uint64_t pass = 0; pass < passes; ++pass) {
        budget.tick(passWork);
        for (const auto& quad : quads) {
            for (unsigned i = 0; i < 4; ++i) {
                const Id v = quad.nodes[i];
                auto& s = stencil[v];
                if (s.sides && !std::has_single_bit(s.sides)) continue;
                for (unsigned step : {1U,3U}) {
                    const Id neighbour = quad.nodes[(i+step)%4];
                    if (!s.sides || (s.sides & points[neighbour].sides & ownerSides[quad.owners])) {
                        s.sum = s.sum + (current[neighbour]-current[v]);
                        ++s.weight;
                    }
                }
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto& s = stencil[i];
            if (s.weight) current[i] = current[i] + s.sum*(.8/s.weight);
            s.sum = {};
            s.weight = 0;
        }
        const double quality = score();
        if (quality == 0) break;
        if (quality > best*(1+1e-12)) {
            best = quality;
            for (std::size_t i = 0; i < n; ++i) points[i].uv = current[i];
        }
    }
}

// Index by body membership, e.g. mask 0b101 is the first and third body.
using Areas = std::array<double, 8>;
Areas contactAreas(std::span<const OcctPadRectangle> bodies, std::span<const OcctBoxFaceContactOutcome> contacts) {
    Areas expected{};
    for (const auto& contact : contacts) {
        unsigned mask = 0;
        for (unsigned i = 0; i < bodies.size(); ++i) {
            if (bodies[i].bodyTag == contact.firstBodyTag || bodies[i].bodyTag == contact.secondBodyTag)
                mask |= 1U<<i;
        }
        require(std::popcount(mask) == 2 && expected[mask] == 0 &&
                std::isfinite(contact.nativeSkinArea) && contact.nativeSkinArea > 0, invalid);
        expected[mask] = contact.nativeSkinArea;
    }
    return expected;
}

std::vector<Quad> quadrangulate(std::span<const OcctPadRectangle> bodies, const Areas& expected,
                                double roundoff, std::vector<Point>& points, Budget& budget) {
    std::vector<Quad> quads;
    {
        const auto regions = arrange(bodies, points, budget);
        std::vector<unsigned> vertexOwners(points.size());
        std::map<Edge,Id> midpoints;
        for (const auto& region : regions) {
            unsigned owners = 0;
            for (unsigned i = 0; i < bodies.size(); ++i) {
                if (((region.halfPlanes >> (4*i)) & 15U) == 15U) owners |= 1U<<i;
            }
            if (!owners) continue;
            budget.tick(region.boundary.size());
            for (Id v : region.boundary) {
                // A zero-area contact at one vertex would still weld two pads
                // via the plate. Require every incident pair to be certified.
                unsigned& touching = vertexOwners[v];
                touching |= owners;
                require(std::has_single_bit(touching) || expected[touching] > 0, invalid);
            }
            quadrantFan(region.boundary, owners, points, midpoints, quads);
        }
    }
    require(!quads.empty(), invalid);
    Areas shared{};
    std::array<double,3> covered{};
    for (const auto& q : quads) {
        budget.tick();
        const auto a = points[q.nodes[0]].uv, c = points[q.nodes[2]].uv;
        const double area = .5*(cross(points[q.nodes[1]].uv-a,c-a) + cross(c-a,points[q.nodes[3]].uv-a));
        if (!std::has_single_bit(q.owners)) shared[q.owners] += area;
        for (unsigned owner = 0; owner < bodies.size(); ++owner) if (q.owners & (1U<<owner)) covered[owner] += area;
        for (unsigned i = 0; i < 4; ++i) {
            const Vec2 edge = points[q.nodes[(i+1)%4]].uv - points[q.nodes[i]].uv;
            const Vec2 next = points[q.nodes[(i+2)%4]].uv - points[q.nodes[(i+1)%4]].uv;
            require(cross(edge,next) > 0, invalid);
        }
    }
    const auto agrees = [](double area, double expected) {
        return expected > 0 && std::abs(area-expected) <= 1e-9*expected;
    };
    for (unsigned mask = 0; mask < expected.size(); ++mask)
        if (expected[mask] > 0) require(agrees(shared[mask],expected[mask]), invalid);
    for (unsigned owner = 0; owner < bodies.size(); ++owner) {
        const auto& p = bodies[owner].corners;
        require(agrees(covered[owner],cross(p[1]-p[0],p[3]-p[0])), invalid);
    }
    refine(points,quads,roundoff,budget);
    smoothSheet(bodies,quads,roundoff,points,budget);
    return quads;
}

mesh::Classification nodeClass(const OcctPadRectangle& body, unsigned sides, int cap) {
    if (!sides) return cap < 0 ? mesh::Classification{3,body.bodyTag} : mesh::Classification{2,body.capFaces[cap]};
    if (std::has_single_bit(sides)) {
        const unsigned i = std::countr_zero(sides);
        return cap < 0 ? mesh::Classification{2,body.sideFaces[i]} : mesh::Classification{1,body.capEdges[cap][i]};
    }
    for (unsigned i = 0; i < 4; ++i) {
        if (sides == ((1U<<i) | (1U<<((i+3)%4))))
            return cap < 0 ? mesh::Classification{1,body.uprightEdges[i]} : mesh::Classification{0,body.vertices[cap][i]};
    }
    throw invalid;
}

struct Counts { std::uint64_t nodes = 0, cells = 0, bytes = 0; };

void extrude(const OcctBoxFrame& frame, const OcctPadRectangle& body, unsigned owner, const std::vector<Point>& points,
             const std::vector<Quad>& quads, Budget& budget, Counts& totals, mesh::Mesh& mesh) {
    const auto& limits = budget.options.geometry;
    const auto sideBits = [owner](unsigned mask) { return (mask >> (4*owner)) & 15; };
    const std::uint64_t nz = divisions(body.z[1]-body.z[0],limits.targetSize,frame.roundoff);
    std::vector<Index> ordinal(points.size(),kInvalidIndex);
    std::uint64_t faces = 0, sides = 0, columns = 0;
    for (const auto& q : quads) {
        budget.tick();
        if (!(q.owners & (1U<<owner))) continue;
        ++faces;
        for (unsigned i = 0; i < 4; ++i) {
            const Id a = q.nodes[i], b = q.nodes[(i+1)%4];
            ordinal[a] = 0;
            sides += sideBits(points[a].sides & points[b].sides) != 0;
        }
    }
    for (auto& id : ordinal) {
        budget.tick();
        if (id == 0) id = static_cast<Index>(columns++);
    }
    require(columns >= 4 && faces > 0 && sides >= 4, invalid);
    const std::uint64_t nodes = columns*(nz+1), hexes = faces*nz;
    const std::uint64_t skins = 2*faces+sides*nz, cells = hexes+skins, connectivity = 8*hexes+4*skins;
    const std::uint64_t bytes = nodes*(sizeof(Vec3)+sizeof(mesh::Classification)) +
                                cells*sizeof(mesh::Cell) + connectivity*sizeof(Index);
    require(nodes <= limits.maximumNodes - totals.nodes && cells <= limits.maximumCells - totals.cells &&
            bytes <= limits.maximumOutputBytes - totals.bytes, Reason::BudgetExceeded);
    totals.nodes += nodes;
    totals.cells += cells;
    totals.bytes += bytes;
    require(totals.nodes <= limits.maximumMeshingWork &&
            totals.cells <= limits.maximumMeshingWork-totals.nodes, Reason::BudgetExceeded);
    const auto scratch = points.capacity()*sizeof(Point) + quads.capacity()*sizeof(Quad) + ordinal.capacity()*sizeof(Index);
    require(totals.bytes <= budget.options.maximumPrimitiveWorkingBytes &&
            scratch <= budget.options.maximumPrimitiveWorkingBytes-totals.bytes, Reason::BudgetExceeded);
    const auto visits = (nz+1)*points.size() + nz*quads.size();
    require(visits <= budget.remaining-budget.used, Reason::BudgetExceeded);
    mesh.reserveAppend(nodes, cells, connectivity);
    for (std::uint64_t k = 0; k <= nz; ++k) {
        const int cap = k == 0 ? 0 : k == nz ? 1 : -1;
        const double z = cap >= 0 ? body.z[cap] : std::lerp(body.z[0],body.z[1],static_cast<double>(k)/nz);
        for (std::size_t i = 0; i < points.size(); ++i) {
            budget.tick();
            if (ordinal[i] == kInvalidIndex) continue;
            const auto& p = points[i];
            mesh.addNode(frame.toWorld({p.uv.u,p.uv.v,z}), nodeClass(body, sideBits(p.sides), cap));
        }
    }
    for (std::uint64_t k = 0; k < nz; ++k) {
        for (const auto& q : quads) {
            budget.tick();
            if (!(q.owners & (1U<<owner))) continue;
            std::array<Index,8> n;
            for (unsigned i = 0; i < 4; ++i) {
                n[i] = static_cast<Index>(k*columns) + ordinal[q.nodes[i]];
                n[i+4] = n[i] + static_cast<Index>(columns);
            }
            mesh.addCell(mesh::CellType::Hex8, n, {3,body.bodyTag});
            if (k == 0) mesh.addCell(mesh::CellType::Quad4, {n[3],n[2],n[1],n[0]}, {2,body.capFaces[0]});
            if (k+1 == nz) mesh.addCell(mesh::CellType::Quad4, {n[4],n[5],n[6],n[7]}, {2,body.capFaces[1]});
            for (unsigned i = 0; i < 4; ++i) {
                const unsigned j = (i+1)%4;
                const unsigned side = sideBits(points[q.nodes[i]].sides & points[q.nodes[j]].sides);
                if (!side) continue;
                require(std::has_single_bit(side), invalid);
                mesh.addCell(mesh::CellType::Quad4, {n[i],n[j],n[j+4],n[i+4]}, {2,body.sideFaces[std::countr_zero(side)]});
            }
        }
    }
}
} // namespace

OcctPadGridOutcome meshOcctPadGrid(const OcctBoxFrame& frame, std::span<const OcctPadRectangle> bodies,
    std::span<const OcctBoxFaceContactOutcome> contacts, const NativeCadMeshOptions& options,
    std::uint64_t remainingWork) noexcept {
    OcctPadGridOutcome result;
    Budget budget{options,std::min(remainingWork,options.geometry.maximumMeshingWork)};
    try {
        budget.tick();
        require(std::isfinite(options.geometry.targetSize) && options.geometry.targetSize > 0, Reason::InvalidRequest);
        require((bodies.size() == 2 || bodies.size() == 3) && contacts.size() == bodies.size()-1, invalid);
        std::vector<Point> points;
        const auto quads = quadrangulate(bodies, contactAreas(bodies,contacts), frame.roundoff, points, budget);
        std::vector<mesh::Mesh> meshes(bodies.size());
        Counts totals;
        for (unsigned owner = 0; owner < bodies.size(); ++owner)
            extrude(frame, bodies[owner], owner, points, quads, budget, totals, meshes[owner]);
        result.bodies.swap(meshes);
        result.reason = Reason::None;
    } catch (Reason reason) { result.reason = reason; }
      catch (const std::bad_alloc&) { result.reason = Reason::AllocationFailed; }
      catch (const std::length_error&) { result.reason = Reason::BudgetExceeded; }
      catch (...) { result.reason = Reason::InternalError; }
    result.workUsed = budget.used;
    return result;
}
} // namespace paacs::geo::detail
