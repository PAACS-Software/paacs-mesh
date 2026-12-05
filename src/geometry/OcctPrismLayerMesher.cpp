// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctPrismLayerMesher.hpp"
#include "OcctPrimitiveRecognition.hpp"
#include "OcctStarMesher.hpp"
#include "OcctElbowStrip.hpp"
#include "paacs/algo/LayeredPatchMesher.hpp"
#include "paacs/mesh/Prism6Jacobian.hpp"
#include "paacs/predicates/Predicates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include "paacs/topo/ElementTraits.hpp"

namespace paacs::geo {
namespace {

using Reason = OcctPrismLayerReason;
using Type = mesh::CellType;
constexpr double infinity = std::numeric_limits<double>::infinity();

struct Refusal { Reason reason; };
void require(bool condition, Reason reason) {
    if (!condition)
        throw Refusal{reason};
}

// A decimal STEP gap and a layer sum can round on opposite sides of an
// exact clearance equality. This allowance applies only to the requested floor.
bool meetsCoreMinimum(double remaining, double minimum, double gap) {
    return remaining >= minimum || minimum - remaining <= 8 * std::numeric_limits<double>::epsilon() * gap;
}

struct Work {
    const OcctPrismLayerOptions& options;
    std::uint64_t used = 0;

    void tick(std::uint64_t amount = 1) {
        require(amount <= options.maximumWork - used, Reason::BudgetExceeded);
        used += amount;
        require(!options.cancellation || !options.cancellation->load(std::memory_order_relaxed),
                Reason::Cancelled);
    }
};

std::uint64_t add(std::uint64_t a, std::uint64_t b) {
    require(b <= (std::numeric_limits<std::uint64_t>::max)() - a, Reason::BudgetExceeded);
    return a + b;
}

std::uint64_t multiply(std::uint64_t count, std::uint64_t width) {
    require(count <= (std::numeric_limits<std::uint64_t>::max)() / width, Reason::BudgetExceeded);
    return count * width;
}

std::uint64_t meshBytes(std::uint64_t nodes, std::uint64_t cells, std::uint64_t connectivity) {
    return add(add(multiply(nodes, sizeof(Vec3) + sizeof(mesh::Classification)),
                   multiply(cells, sizeof(mesh::Cell))), multiply(connectivity, sizeof(Index)));
}

Reason nativeReason(NativeCadMeshReason reason, Reason fallback) {
    switch (reason) {
    case NativeCadMeshReason::None: return Reason::None;
    case NativeCadMeshReason::BudgetExceeded: return Reason::BudgetExceeded;
    case NativeCadMeshReason::Cancelled: return Reason::Cancelled;
    case NativeCadMeshReason::AllocationFailed: return Reason::AllocationFailed;
    case NativeCadMeshReason::InternalError: return Reason::InternalError;
    default: return fallback;
    }
}

Reason coreReason(algo::PrimitiveReason reason) {
    switch (reason) {
    case algo::PrimitiveReason::OutputBudget:
    case algo::PrimitiveReason::WorkingBudget: return Reason::BudgetExceeded;
    case algo::PrimitiveReason::Cancelled: return Reason::Cancelled;
    case algo::PrimitiveReason::AllocationFailed: return Reason::AllocationFailed;
    case algo::PrimitiveReason::GeometryTolerance: return Reason::GeometryTolerance;
    default: return Reason::CoreMeshingFailed;
    }
}

int capRole(mesh::Classification classification) {
    if (classification.dim == 1) {
        if (classification.tag == 101 || classification.tag == 103)
            return 2;
        if (classification.tag == 102 || classification.tag == 104)
            return 3;
    }
    if (classification.dim == 2 && (classification.tag == 2 || classification.tag == 3))
        return classification.tag;
    return 0;
}

struct WallNode {
    int role = 0;
    Index firstColumnNode = kInvalidIndex;
};

struct ShellCounts {
    std::uint64_t triangles = 0, ringEdges = 0, nodes = 0;
};

bool selectedWall(const std::array<bool, 5>& selected, const mesh::Cell& cell) {
    return cell.type == Type::Tri3 && cell.onEntity.tag > 0 && cell.onEntity.tag < 5 &&
           selected[static_cast<std::size_t>(cell.onEntity.tag)];
}

ShellCounts indexWalls(const mesh::Mesh& core, const std::array<bool, 5>& selected,
                       std::vector<WallNode>& nodes, Work& work) {
    ShellCounts counts;
    for (Index cell = 0; cell < core.cellCount(); ++cell) {
        work.tick();
        const auto& entry = core.cell(cell);
        if (!selectedWall(selected, entry))
            continue;
        ++counts.triangles;
        const auto* ids = core.cellNodes(cell);
        for (int i = 0; i < 3; ++i) {
            auto& node = nodes[ids[i]];
            require(node.role == 0 || node.role == entry.onEntity.tag, Reason::InvalidLayerGeometry);
            if (node.role == 0) {
                node.role = entry.onEntity.tag;
                ++counts.nodes;
            }
            const auto cap = capRole(core.nodeClass(ids[i]));
            if (cap && cap == capRole(core.nodeClass(ids[(i + 1) % 3])))
                ++counts.ringEdges;
        }
    }
    require(counts.triangles > 0 && counts.nodes > 0, Reason::InvalidLayerGeometry);
    return counts;
}

Vec3 wallDirection(const algo::PrimitiveShape& shape, Vec3 point) {
    const auto delta = point - shape.origin;
    const auto planar = delta - shape.axis * delta.dot(shape.axis);
    if (shape.kind == algo::PrimitiveKind::Elbow)
        return (delta - planar.normalized() * shape.majorRadius).normalized();
    return planar.normalized();
}

void emitColumns(const algo::PrimitiveShape& shape, const mesh::Mesh& core,
                 const algo::LayerSchedule& schedule, std::vector<WallNode>& index,
                 const std::array<OcctPrismLayerPatchReport*, 5>& reports,
                 mesh::Mesh& mesh, Work& work) {
    for (Index i = 0; i < core.nodeCount(); ++i) {
        work.tick();
        const auto original = core.nodeClass(i);
        const auto cap = capRole(original);
        mesh.addNode(core.node(i), index[i].role ? (cap ? mesh::Classification{2, cap}
                                                        : mesh::Classification{3, 1}) : original);
    }
    for (Index i = 0; i < core.nodeCount(); ++i) {
        auto& node = index[i];
        if (node.role == 0)
            continue;
        work.tick(schedule.wallLayers);
        const auto cap = capRole(core.nodeClass(i));
        const auto point = core.node(i);
        const Vec3 direction = wallDirection(shape, point) * (node.role == 4 ? -1 : 1);
        require(direction.norm2() > .9, Reason::InvalidLayerGeometry);
        node.firstColumnNode = mesh.nodeCount();
        Vec3 previous{};
        double previousHeight = 0;
        auto& report = *reports[static_cast<std::size_t>(node.role)];
        for (std::uint32_t layer = 0; layer <= schedule.wallLayers; ++layer) {
            const auto p = layer < schedule.wallLayers
                ? point + direction * (schedule.wallThickness - schedule.offsets[layer]) : point;
            if (layer < schedule.wallLayers) {
                const auto cls = layer == 0 ? core.nodeClass(i) : cap ? mesh::Classification{2, cap}
                                                                    : mesh::Classification{3, 1};
                mesh.addNode(p, cls);
            }
            if (layer > 0) {
                const double h = (p - previous).norm();
                require(h > 0 && std::isfinite(h), Reason::InvalidLayerGeometry);
                if (layer == 1) {
                    report.minimumFirstLayerThickness = std::min(report.minimumFirstLayerThickness, h);
                    report.maximumFirstLayerThickness = std::max(report.maximumFirstLayerThickness, h);
                } else {
                    const auto growth = h / previousHeight;
                    require(std::isfinite(growth), Reason::InvalidLayerGeometry);
                    report.minimumGrowth = std::min(report.minimumGrowth, growth);
                    report.maximumGrowth = std::max(report.maximumGrowth, growth);
                }
                previousHeight = h;
            }
            previous = p;
        }
        const double total = (point - mesh.node(node.firstColumnNode)).norm();
        require(total > 0 && std::isfinite(total), Reason::InvalidLayerGeometry);
        report.minimumTotalThickness = std::min(report.minimumTotalThickness, total);
        report.maximumTotalThickness = std::max(report.maximumTotalThickness, total);
    }
}

double emitCells(const mesh::Mesh& core, const std::array<bool, 5>& selected,
                 const std::vector<WallNode>& nodes, const algo::LayerSchedule& schedule,
                 mesh::Mesh& mesh, double& minimumJacobian, Work& work) {
    const auto column = [&](Index id, std::uint32_t layer) {
        return layer == schedule.wallLayers ? id : nodes[id].firstColumnNode + layer;
    };
    long double volume = 0;
    for (Index cell = 0; cell < core.cellCount(); ++cell) {
        work.tick();
        const auto& entry = core.cell(cell);
        const auto* ids = core.cellNodes(cell);
        if (!selectedWall(selected, entry)) {
            mesh.addCell(entry.type, {ids, static_cast<std::size_t>(mesh::nodesPerCell(entry.type))},
                         entry.onEntity);
            if (entry.type == Type::Tet4)
                volume += predicates::orient3dDeterminantEstimate(core.node(ids[0]), core.node(ids[1]),
                    core.node(ids[2]), core.node(ids[3])) / 6.;
            continue;
        }
        const std::array inward{ids[0], ids[2], ids[1]};
        for (std::uint32_t layer = 0; layer < schedule.wallLayers; ++layer) {
            work.tick();
            const std::array prism{column(inward[0], layer), column(inward[1], layer),
                column(inward[2], layer), column(inward[0], layer + 1),
                column(inward[1], layer + 1), column(inward[2], layer + 1)};
            std::array<Vec3, 6> points{};
            std::transform(prism.begin(), prism.end(), points.begin(),
                           [&](Index id) { return mesh.node(id); });
            const auto certificate = mesh::certifyPrism6Jacobian(points);
            require(certificate.certified, Reason::InvalidLayerGeometry);
            minimumJacobian = std::min(minimumJacobian, certificate.minimumJacobian);
            volume += certificate.volume;
            mesh.addCell(Type::Prism6, prism, {3, 1});
            if (layer == 0)
                mesh.addCell(Type::Tri3, {prism[0], prism[2], prism[1]}, entry.onEntity);
            for (int i = 0; i < 3; ++i) {
                const auto j = (i + 1) % 3;
                const auto cap = capRole(core.nodeClass(inward[i]));
                if (cap && cap == capRole(core.nodeClass(inward[j])))
                    mesh.addCell(Type::Quad4, {prism[i], prism[j], prism[j + 3], prism[i + 3]}, {2, cap});
            }
        }
    }
    return static_cast<double>(volume);
}

void checkExterior(const mesh::Mesh& mixed, std::uint64_t triangles, std::uint64_t outputBytes,
                   double meshVolume, Work& work, OcctPrismLayerOutcome& out,
                   std::uint64_t validationBudget=UINT64_MAX) {
    // Side faces are already triangles. The cap quads follow the recognized
    // analytic cap planes, so the diagonalization is only for the shell audit.
    const auto& o = work.options;
    const auto nodeLimit = std::min(multiply(triangles, 3), std::uint64_t(mixed.nodeCount()));
    const auto indexBytes = multiply(mixed.nodeCount(), sizeof(Index));
    const auto exteriorBytes = meshBytes(nodeLimit, triangles, multiply(triangles, 3));
    const auto workingBytes = add(outputBytes, add(indexBytes, exteriorBytes));
    require(workingBytes < o.maximumWorkingBytes, Reason::BudgetExceeded);
    std::vector<Index> remap(mixed.nodeCount(), kInvalidIndex);
    mesh::Mesh exterior;
    exterior.reserveAppend(nodeLimit, triangles, multiply(triangles, 3));
    for (Index i = 0; i < mixed.cellCount(); ++i) {
        const auto& cell = mixed.cell(i);
        if (cell.onEntity.dim != 2)
            continue;
        work.tick();
        const auto* source = mixed.cellNodes(i);
        std::array<Index, 4> ids{};
        const auto size = mesh::nodesPerCell(cell.type);
        require(size == 3 || size == 4, Reason::BoundaryAuditFailed);
        for (int j = 0; j < size; ++j) {
            auto& id = remap[source[j]];
            if (id == kInvalidIndex)
                id = exterior.addNode(mixed.node(source[j]), mixed.nodeClass(source[j]));
            ids[j] = id;
        }
        exterior.addCell(Type::Tri3, {ids[0], ids[1], ids[2]}, cell.onEntity);
        if (size == 4)
            exterior.addCell(Type::Tri3, {ids[0], ids[2], ids[3]}, cell.onEntity);
    }
    require(triangles == static_cast<std::uint64_t>(exterior.cellCount()), Reason::BoundaryAuditFailed);
    detail::OcctStarOptions limits;
    limits.maximumWork = std::min(o.maximumWork - work.used, validationBudget);
    limits.maximumBoundaryNodes = nodeLimit;
    limits.maximumBoundaryTriangles = triangles;
    limits.maximumWorkingBytes = o.maximumWorkingBytes - workingBytes;
    limits.cancellation = o.cancellation;
    const auto certificate = detail::certifyOcctBoundarySurface(exterior, limits);
    work.tick(certificate.workUsed);
    require(certificate.reason != detail::OcctStarReason::AllocationFailed, Reason::AllocationFailed);
    require(certificate.reason != detail::OcctStarReason::Cancelled, Reason::Cancelled);
    require(certificate.reason != detail::OcctStarReason::WorkBudget &&
            certificate.reason != detail::OcctStarReason::OutputBudget, Reason::BudgetExceeded);
    require(certificate.certified && certificate.embedded && certificate.connectedShells == 1 &&
            std::abs(certificate.signedVolume - meshVolume) <= 1e-9 * meshVolume,
            Reason::BoundaryAuditFailed);
    out.exteriorEmbedded = true;
}

struct DuctCounts {
    std::uint64_t bytes, tets, prisms, exteriorTriangles;
};

DuctCounts reserveDuctGrid(int nu, int nv, int lower, int core, int upper, Work &work,
                           mesh::Mesh &mixed) {
    const auto &o = work.options;
    const int nw = lower + core + upper;
    const auto patches = multiply(nu, nv);
    const auto nodes = multiply(multiply(nu + 1, nv + 1), nw + 1);
    require(nodes <= o.maximumNodes && nodes <= INT32_MAX, Reason::BudgetExceeded);
    const auto tets = multiply(multiply(patches, core), 6);
    const auto prisms = multiply(multiply(patches, lower + upper), 2);
    const auto endTris = multiply(patches, 4);
    const auto perimeter = 2ULL * (nu + nv);
    const auto sideTris = multiply(2ULL * core, perimeter);
    const auto sideQuads = multiply(lower + upper, perimeter);
    const auto cells = tets + prisms + endTris + sideTris + sideQuads;
    const auto links = tets * 4 + prisms * 6 + (endTris + sideTris) * 3 + sideQuads * 4;
    const auto bytes = meshBytes(nodes, cells, links);
    require(nodes <= o.maximumNodes && cells <= o.maximumCells && links <= INT32_MAX &&
                bytes <= o.maximumOutputBytes && bytes < o.maximumWorkingBytes,
            Reason::BudgetExceeded);
    work.tick(nodes + cells);
    mixed.reserveAppend(nodes, cells, links);
    return {bytes, tets, prisms, endTris + sideTris + 2 * sideQuads};
}

template <class BoundaryFaces>
void emitDuctCells(int nu, int nv, int lower, int core, int upper, Work &work, mesh::Mesh &mixed,
                   OcctPrismLayerOutcome &out, int bodyTag, BoundaryFaces faceTags) {
    const int nw = lower + core + upper;
    const auto node = [&](int i, int j, int k) -> Index {
        return (k * (nv + 1) + j) * (nu + 1) + i;
    };
    constexpr int tet[6][4] = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6},
                               {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
    out.minimumPrismJacobianBound = infinity;
    for (int k = 0; k < nw; ++k) {
        work.tick();
        const bool layered = k < lower || k >= lower + core;
        for (int j = 0; j < nv; ++j)
            for (int i = 0; i < nu; ++i) {
                const std::array n{node(i, j, k),
                                   node(i + 1, j, k),
                                   node(i + 1, j + 1, k),
                                   node(i, j + 1, k),
                                   node(i, j, k + 1),
                                   node(i + 1, j, k + 1),
                                   node(i + 1, j + 1, k + 1),
                                   node(i, j + 1, k + 1)};
                if (layered) {
                    for (int half = 0; half < 2; ++half) {
                        const std::array ids{n[0], n[1 + half], n[2 + half],
                                             n[4], n[5 + half], n[6 + half]};
                        std::array<Vec3, 6> coords;
                        for (int l = 0; l < 6; ++l)
                            coords[l] = mixed.node(ids[l]);
                        const auto jac = mesh::certifyPrism6Jacobian(coords);
                        require(jac.certified, Reason::InvalidLayerGeometry);
                        out.minimumPrismJacobianBound =
                            std::min(out.minimumPrismJacobianBound, jac.minimumJacobian);
                        mixed.addCell(Type::Prism6, ids, {3, bodyTag});
                    }
                } else
                    for (const auto &t : tet)
                        mixed.addCell(Type::Tet4, {n[t[0]], n[t[1]], n[t[2]], n[t[3]]},
                                      {3, bodyTag});
                const auto tags = faceTags(i, j, k);
                for (unsigned f = 0; f < tags.size(); ++f) {
                    if (!tags[f])
                        continue;
                    const auto &quad = topo::detail::kHexFaces[f];
                    const auto q = [&](unsigned slot) {
                        return n[quad.v[(slot + (f >= 4 ? 1 : 0)) % 4]];
                    };
                    const mesh::Classification cls{2, tags[f]};
                    if (layered && f >= 2)
                        mixed.addCell(Type::Quad4, {q(0), q(1), q(2), q(3)}, cls);
                    else {
                        mixed.addCell(Type::Tri3, {q(0), q(1), q(2)}, cls);
                        mixed.addCell(Type::Tri3, {q(0), q(2), q(3)}, cls);
                    }
                }
            }
    }
}

void qualifyDuct(const OcctModel &model, const GSolid &solid, const mesh::Mesh &mixed,
                 const DuctCounts &counts, Work &work, OcctPrismLayerOutcome &out) {
    const auto &o = work.options;
    auto audit = o.auditLimits;
    audit.cellVolumes = {};
    audit.cancellation = o.cancellation;
    audit.maximumTemporaryBytes =
        std::min(audit.maximumTemporaryBytes, o.maximumWorkingBytes - counts.bytes);
    out.audit = mesh::auditLinearVolumeBoundary(mixed, audit);
    require(!out.audit.budgetExceeded, Reason::BudgetExceeded);
    require(!out.audit.cancelled, Reason::Cancelled);
    require(!out.audit.allocationFailed, Reason::AllocationFailed);
    require(out.audit.valid, Reason::BoundaryAuditFailed);
    out.quality = algo::analyzeMixedMeshQuality(mixed);
    require(!out.quality.allocationFailed, Reason::AllocationFailed);
    require(out.quality.valid, Reason::InvalidLayerGeometry);
    out.meshVolume = out.quality.totalVolume;
    out.cadVolume = model.volume(solid.tag());
    out.relativeVolumeError = std::abs(out.meshVolume - out.cadVolume) / out.cadVolume;
    require(out.relativeVolumeError <= o.maximumRelativeVolumeError, Reason::GeometryTolerance);
    const auto validationStart = work.used;
    for (Index id = 0; id < mixed.cellCount(); ++id) {
        const auto &cell = mixed.cell(id);
        if (cell.onEntity.dim != 2)
            continue;
        work.tick();
        require(work.used - validationStart <= o.maximumValidationWork, Reason::BudgetExceeded);
        Vec3 center{};
        const int n = mesh::nodesPerCell(cell.type);
        for (int j = 0; j < n; ++j)
            center = center + mixed.node(mixed.cellNodes(id)[j]);
        center = center / double(n);
        Vec2 uv;
        Vec3 projected;
        require(model.face(cell.onEntity.tag)->projectPoint(center, uv, projected) &&
                    (center - projected).norm() <=
                        (model.face(cell.onEntity.tag)->kind() == SurfaceKind::Cylinder
                             ? out.chordErrorBound
                             : 0.) +
                            std::max(1e-9, 8 * model.tolerance(2, cell.onEntity.tag)),
                Reason::GeometryTolerance);
    }
    checkExterior(mixed, counts.exteriorTriangles, counts.bytes, out.meshVolume, work, out,
                  o.maximumValidationWork - (work.used - validationStart));
    out.prism6 = counts.prisms;
    out.tet4 = counts.tets;
}

template <class PointAt>
void measureColumn(OcctPrismLayerPatchReport &patch, Vec3 normal, unsigned count, PointAt at) {
    double previous = 0;
    for (unsigned k = 1; k <= count; ++k) {
        const double height = std::abs((at(k) - at(k - 1)).dot(normal));
        require(height > 0 && std::isfinite(height), Reason::InvalidLayerGeometry);
        if (k == 1) {
            patch.minimumFirstLayerThickness = std::min(patch.minimumFirstLayerThickness, height);
            patch.maximumFirstLayerThickness = std::max(patch.maximumFirstLayerThickness, height);
        } else {
            patch.minimumGrowth = std::min(patch.minimumGrowth, height / previous);
            patch.maximumGrowth = std::max(patch.maximumGrowth, height / previous);
        }
        previous = height;
    }
    const double depth = std::abs((at(count) - at(0)).dot(normal));
    patch.minimumTotalThickness = std::min(patch.minimumTotalThickness, depth);
    patch.maximumTotalThickness = std::max(patch.maximumTotalThickness, depth);
}

// Opposite planar quadrilateral patches with four parallel straight joining
// edges. The gap can vary across the patch. Heights are measured perpendicular
// to each original CAD plane, including when the two planes are not parallel.
void planarLayers(const OcctModel &model, const GSolid &solid, Work &work,
                  OcctPrismLayerOutcome &out, mesh::Mesh &destination) {
    const auto &o = work.options;
    const auto faceTags = solid.boundaryFaceTags();
    std::map<int, std::set<int>> corners;
    std::map<std::pair<int, int>, int> edgeTags;
    for (const int tag : faceTags) {
        work.tick();
        const auto wires = model.boundaryUses(tag);
        require(model.face(tag)->kind() == SurfaceKind::Plane && wires.size() == 1 &&
                    wires.front().edges.size() == 4,
                Reason::UnsupportedBody);
        for (const auto &edge : wires.front().edges) {
            require(model.edge(edge.edgeTag)->kind() == CurveKind::Line && !edge.degenerated,
                    Reason::UnsupportedBody);
            corners[tag].insert(edge.startVertexTag);
            edgeTags.emplace(std::minmax(edge.startVertexTag, edge.endVertexTag), edge.edgeTag);
        }
        require(corners[tag].size() == 4, Reason::UnsupportedBody);
    }
    const int source = o.wallFaceTags.front();
    require(corners.contains(source), Reason::UnsupportedWallFace);
    int target = -1;
    for (const auto &[tag, ids] : corners) {
        if (std::ranges::none_of(ids, [&](int id) { return corners.at(source).contains(id); })) {
            require(target < 0, Reason::UnsupportedBody);
            target = tag;
        }
    }
    const bool both = o.wallFaceTags.size() == 2;
    require(target > 0 && (!both || target == o.wallFaceTags.back()), Reason::UnsupportedWallFace);
    std::array<int, 4> base{}, top{}, side{};
    std::array<Vec3, 4> a{}, b{};
    for (int j = 0; j < 4; ++j) {
        base[j] = model.boundaryUses(source).front().edges[j].startVertexTag;
        for (const int id : corners.at(target))
            if (edgeTags.contains(std::minmax(base[j], id))) {
                require(top[j] == 0, Reason::UnsupportedBody);
                top[j] = id;
            }
        require(top[j] > 0, Reason::UnsupportedBody);
        a[j] = model.vertex(base[j])->position();
        b[j] = model.vertex(top[j])->position();
    }
    if ((a[1] - a[0]).cross(a[3] - a[0]).dot(b[0] - a[0]) < 0) {
        std::swap(base[1], base[3]);
        std::swap(top[1], top[3]);
        std::swap(a[1], a[3]);
        std::swap(b[1], b[3]);
    }
    require(std::set<int>(top.begin(), top.end()).size() == 4, Reason::UnsupportedBody);
    const Vec3 axis = (b[0] - a[0]) / (b[0] - a[0]).norm();
    const auto n0 = model.surfaceDescriptor(source)->axis;
    const auto n1 = model.surfaceDescriptor(target)->axis;
    const double cos0 = std::abs(n0.dot(axis)), cos1 = std::abs(n1.dot(axis));
    require(cos0 > 1e-8 && cos1 > 1e-8, Reason::UnsupportedBody);
    double minGap = infinity, maxGap = 0;
    for (int j = 0; j < 4; ++j) {
        const auto path = b[j] - a[j];
        const double gap = path.dot(axis);
        // STEP text rounds transformed coordinates. Bound transverse drift by
        // both the imported endpoint tolerances and a small angular allowance.
        const double endpointTol = model.tolerance(0, base[j]) + model.tolerance(0, top[j]);
        const double alignmentTol = std::max(1e-12 * gap, std::min(endpointTol, 1e-8 * gap));
        require(gap > 0 && path.cross(axis).norm() <= alignmentTol, Reason::UnsupportedBody);
        minGap = std::min(minGap, gap);
        maxGap = std::max(maxGap, gap);
        const int next = (j + 1) % 4;
        const std::set ring{base[j], base[next], top[j], top[next]};
        for (const auto &[tag, ids] : corners)
            if (ids == ring)
                side[j] = tag;
        require(side[j] > 0, Reason::UnsupportedBody);
    }
    out.gapFaces = {source, target};
    out.minimumColumnGap = minGap;
    algo::LayerScheduleRequest request;
    request.wallLayers = o.layers;
    request.firstLayerThickness = o.firstLayerThickness;
    request.growthRatio = request.maximumAllowedGrowth = o.growthRatio;
    request.totalDepth = 0;
    request.maximumBytes = std::min(request.maximumBytes, o.maximumWorkingBytes);
    const auto schedule = algo::planLayerSchedule(request);
    require(schedule.reason != algo::LayerScheduleReason::AllocationFailed,
            Reason::AllocationFailed);
    require(schedule.planned, Reason::BudgetExceeded);
    unsigned count = o.layers;
    const auto consumed = [&](unsigned l) {
        return schedule.offsets[l] * (1 / cos0 + (both ? 1 / cos1 : 0));
    };
    const auto fits = [&](unsigned n) {
        const double remaining = minGap - consumed(n);
        return consumed(n) < minGap * (1 - 1e-12) && meetsCoreMinimum(remaining, o.minimumCoreThickness, minGap);
    };
    while (o.fitLayersToGap && count && !fits(count))
        --count;
    require(count > 0 && fits(count), Reason::LayersConsumeCore);
    out.achievedCoreThickness = minGap - consumed(count);
    const auto steps = [&](double distance) {
        const double n = std::ceil(distance / o.targetSize);
        require(std::isfinite(n) && n <= 1000000, Reason::BudgetExceeded);
        return std::max(1, static_cast<int>(n));
    };
    const auto tangential = [&](int j) {
        const int k = (j + 1) % 4;
        return std::max((a[j] - a[k]).norm(), (b[j] - b[k]).norm());
    };
    const int nu = steps(std::max(tangential(0), tangential(2)));
    const int nv = steps(std::max(tangential(1), tangential(3)));
    const int core = steps(maxGap - consumed(count));
    const int lower = static_cast<int>(count), upper = both ? lower : 0, nw = lower + core + upper;
    mesh::Mesh mixed;
    const auto counts = reserveDuctGrid(nu, nv, lower, core, upper, work, mixed);
    const auto blend = [](const auto &q, double u, double v) {
        return (q[0] * (1 - u) + q[1] * u) * (1 - v) + (q[3] * (1 - u) + q[2] * u) * v;
    };
    const auto classifier = [&](int i, int j, int k) -> mesh::Classification {
        const bool end = k == 0 || k == nw;
        const auto &ring = k == nw ? top : base;
        const int corner = j == 0    ? (i == 0    ? 0
                                        : i == nu ? 1
                                                  : -1)
                           : j == nv ? (i == nu  ? 2
                                        : i == 0 ? 3
                                                 : -1)
                                     : -1;
        const int edge = j == 0 ? 0 : i == nu ? 1 : j == nv ? 2 : i == 0 ? 3 : -1;
        if (corner >= 0) {
            if (end)
                return {0, ring[corner]};
            return {1, edgeTags.at(std::minmax(base[corner], top[corner]))};
        }
        if (edge >= 0 && end)
            return {1, edgeTags.at(std::minmax(ring[edge], ring[(edge + 1) % 4]))};
        if (edge >= 0)
            return {2, side[edge]};
        if (end)
            return {2, k == 0 ? source : target};
        return {3, solid.tag()};
    };
    for (int k = 0; k <= nw; ++k) {
        work.tick();
        for (int j = 0; j <= nv; ++j)
            for (int i = 0; i <= nu; ++i) {
                const double u = double(i) / nu, v = double(j) / nv;
                const auto p = blend(a, u, v), q = blend(b, u, v);
                const double gap = (q - p).dot(axis);
                const double along = k <= lower ? schedule.offsets[k] / cos0
                                     : k >= lower + core
                                         ? gap - schedule.offsets[nw - k] / cos1
                                         : schedule.offsets[count] / cos0 +
                                               (gap - consumed(count)) * double(k - lower) / core;
                mixed.addNode(k == 0 ? p : k == nw ? q : p + axis * along, classifier(i, j, k));
            }
    }
    const auto node = [&](int i, int j, int k) -> Index {
        return (k * (nv + 1) + j) * (nu + 1) + i;
    };
    emitDuctCells(nu, nv, lower, core, upper, work, mixed, out, solid.tag(),
                  [&](int i, int j, int k) {
                      return std::array{k == 0 ? source : 0,       k == nw - 1 ? target : 0,
                                        j == 0 ? side[0] : 0,      i == nu - 1 ? side[1] : 0,
                                        j == nv - 1 ? side[2] : 0, i == 0 ? side[3] : 0};
                  });
    qualifyDuct(model, solid, mixed, counts, work, out);
    out.interfaceTriangles = 2ULL * nu * nv * (both ? 2 : 1);
    out.layersReduced = count != o.layers;
    for (int tag : o.wallFaceTags) {
        OcctPrismLayerPatchReport patch;
        patch.faceTag = tag;
        patch.layers = count;
        patch.minimumFirstLayerThickness = patch.minimumTotalThickness = infinity;
        if (count > 1) {
            patch.minimumGrowth = infinity;
            patch.maximumGrowth = 0;
        }
        const bool upperWall = tag == target;
        const Vec3 normal = upperWall ? n1 : n0;
        for (int j = 0; j <= nv; ++j)
            for (int i = 0; i <= nu; ++i) {
                const auto at = [&](int k) {
                    return mixed.node(node(i, j, upperWall ? nw - k : k));
                };
                measureColumn(patch, normal, count, at);
            }
        out.patches.push_back(patch);
    }
    out.reason = Reason::None;
    out.published = true;
    out.destinationUnchanged = false;
    destination.swap(mixed);
}

// A seam station is shared by both adjoining patches and both cores.
// Make one column per station, independently of the wall tag selection order.
void elbowLayers(const OcctModel &model, const GSolid &solid, Work &work,
                 OcctPrismLayerOutcome &out, mesh::Mesh &destination) {
    const auto &o = work.options;
    const auto geometry = detail::recognizeElbowStrip(model, solid);
    require(geometry.has_value(), Reason::UnsupportedBody);
    const auto &strip = *geometry;
    std::set<int> requested(o.wallFaceTags.begin(), o.wallFaceTags.end());
    require(requested.size() == o.wallFaceTags.size(), Reason::InvalidRequest);
    bool selected[2]{};
    for (int side = 0; side < 2; ++side) {
        int matched = 0;
        for (const auto &edge : strip.side[side])
            matched += requested.erase(edge.face) != 0;
        require(matched == 0 || matched == 3, Reason::UnsupportedWallFace);
        selected[side] = matched == 3;
    }
    require(requested.empty() && (selected[0] || selected[1]), Reason::UnsupportedWallFace);
    algo::LayerScheduleRequest request;
    request.wallLayers = o.layers;
    request.firstLayerThickness = o.firstLayerThickness;
    request.growthRatio = request.maximumAllowedGrowth = o.growthRatio;
    request.maximumBytes = std::min(request.maximumBytes, o.maximumWorkingBytes);
    request.totalDepth = 0;
    const auto schedule = algo::planLayerSchedule(request);
    require(schedule.reason != algo::LayerScheduleReason::AllocationFailed,
            Reason::AllocationFailed);
    require(schedule.planned, Reason::BudgetExceeded);
    const int sides = int(selected[0]) + int(selected[1]);
    auto count = o.layers;
    out.gapFaces = {strip.side[0][1].face, strip.side[1][1].face};
    out.minimumColumnGap = strip.gap;
    const auto fits = [&](unsigned n) {
        const double used = sides * schedule.offsets[n];
        return used < strip.gap * (1 - 1e-12) && meetsCoreMinimum(strip.gap - used, o.minimumCoreThickness, strip.gap);
    };
    while (o.fitLayersToGap && count && !fits(count)) --count;
    require(count && fits(count), Reason::LayersConsumeCore);
    auto divisions = [](double n) {
        require(std::isfinite(n) && n <= 1000000, Reason::BudgetExceeded);
        return std::max(1, int(std::ceil(n)));
    };
    const int lower = selected[0] ? int(count) : 0, upper = selected[1] ? int(count) : 0;
    const double residual = strip.gap - sides * schedule.offsets[count];
    const int core = divisions(residual / o.targetSize), nw = lower + core + upper;
    const int nv = divisions(strip.rise.norm() / o.targetSize);
    const double chord = o.maximumChordError > 0
                             ? o.maximumChordError
                             : std::min(.01 * o.targetSize, .002 * strip.radius);
    // Sagitta = 2 R sin^2(delta/4). The angular cap also bounds
    // the relative annular-sector volume deficit 1 - sin(delta)/delta.
    const double angleLimit =
        std::min(4 * std::asin(std::sqrt(std::min(.5, chord / (2 * strip.radius)))),
                 std::sqrt(4 * o.maximumRelativeVolumeError));
    std::array<int, 3> steps;
    for (int s = 0; s < 3; ++s)
        steps[s] =
            divisions(std::max(strip.side[0][s].edge->length(), strip.side[1][s].edge->length()) /
                      o.targetSize);
    steps[1] = std::max(steps[1], divisions(strip.angle / angleLimit));
    const int nu = steps[0] + steps[1] + steps[2];
    const double half = std::sin(strip.angle / (4 * steps[1]));
    out.chordErrorBound = 2 * strip.radius * half * half;
    require(out.chordErrorBound <= chord, Reason::GeometryTolerance);
    out.achievedCoreThickness = residual;
    auto region = [&](int i) { return i < steps[0] ? 0 : i < steps[0] + steps[1] ? 1 : 2; };
    mesh::Mesh mixed;
    auto counts = reserveDuctGrid(nu, nv, lower, core, upper, work, mixed);
    struct Column {
        Vec3 a, b;
    };
    const auto columnBytes = multiply(nu + 1, sizeof(Column));
    require(columnBytes <= o.maximumWorkingBytes - counts.bytes, Reason::BudgetExceeded);
    {
        std::vector<Column> columns;
        columns.reserve(nu + 1);
        for (int s = 0; s < 3; ++s)
            for (int i = 0; i < steps[s] + int(s == 2); ++i) {
                const double t = double(i) / steps[s];
                columns.push_back({strip.side[0][s].point(t), strip.side[1][s].point(t)});
            }
        const bool flip =
            strip.side[0][0].tangent(0).cross(strip.rise).dot(columns[0].b - columns[0].a) < 0;
        const auto cap = [&](bool end) { return end != flip ? strip.top : strip.base; };
        auto mask = [&](int face) { return strip.faceBits.at(face); };
        for (int k = 0; k <= nw; ++k) {
            const double depth = k <= lower          ? schedule.offsets[k]
                                 : k >= lower + core ? strip.gap - schedule.offsets[nw - k]
                                                     : schedule.offsets[lower] +
                                                           residual * (double(k - lower) / core);
            for (int j = 0; j <= nv; ++j) {
                work.tick();
                const Vec3 rise = strip.rise * (double(flip ? nv - j : j) / nv);
                const unsigned capMask = (j == 0 || j == nv) ? mask(cap(j == nv)) : 0;
                for (int i = 0; i <= nu; ++i) {
                    unsigned entity = capMask;
                    if (i == 0 || i == nu)
                        entity |= mask(i == 0 ? strip.inlet : strip.outlet);
                    if (k == 0 || k == nw) {
                        const auto &side = strip.side[k == nw];
                        if (i)
                            entity |= mask(side[region(i - 1)].face);
                        if (i < nu)
                            entity |= mask(side[region(i)].face);
                    }
                    const auto found = strip.entities.find(entity);
                    require(found != strip.entities.end(), Reason::UnsupportedBody);
                    const auto &c = columns[i];
                    mixed.addNode(c.a + (c.b - c.a) * (depth / strip.gap) + rise, found->second);
                }
            }
        }
        emitDuctCells(nu, nv, lower, core, upper, work, mixed, out, solid.tag(),
                      [&](int i, int j, int k) {
                          const int s = region(i);
                          return std::array{k == 0 ? strip.side[0][s].face : 0,
                                            k == nw - 1 ? strip.side[1][s].face : 0,
                                            j == 0 ? cap(false) : 0,
                                            i == nu - 1 ? strip.outlet : 0,
                                            j == nv - 1 ? cap(true) : 0,
                                            i == 0 ? strip.inlet : 0};
                      });
        for (int side = 0; side < 2; ++side) {
            if (!selected[side])
                continue;
            int first = 0;
            for (int s = 0; s < 3; ++s) {
                OcctPrismLayerPatchReport patch;
                patch.faceTag = strip.side[side][s].face;
                patch.layers = count;
                patch.minimumFirstLayerThickness = patch.minimumTotalThickness = infinity;
                if (count > 1) {
                    patch.minimumGrowth = infinity;
                    patch.maximumGrowth = 0;
                }
                for (int i = first; i <= first + steps[s]; ++i) {
                    const auto normal = (columns[i].b - columns[i].a).normalized();
                    for (int j = 0; j <= nv; ++j) {
                        work.tick(count);
                        auto at = [&](unsigned layer) {
                            const int k = side ? nw - int(layer) : int(layer);
                            return mixed.node((k * (nv + 1) + j) * (nu + 1) + i);
                        };
                        measureColumn(patch, normal, count, at);
                    }
                }
                out.patches.push_back(patch);
                first += steps[s];
            }
        }
    }
    qualifyDuct(model, solid, mixed, counts, work, out);
    out.interfaceTriangles = 2ULL * nu * nv * sides;
    out.layersReduced = count != o.layers;
    out.reason = Reason::None;
    out.published = true;
    out.destinationUnchanged = false;
    destination.swap(mixed);
}

} // namespace

const char* occtPrismLayerReasonName(OcctPrismLayerReason reason) noexcept {
    constexpr const char* names[]{"none", "invalid_request", "unsupported_body", "unsupported_wall_face",
        "layers_consume_core", "budget_exceeded", "cancelled", "core_meshing_failed", "invalid_layer_geometry",
        "boundary_audit_failed", "geometry_tolerance", "allocation_failed", "internal_error"};
    const auto index = static_cast<std::size_t>(reason);
    return index < std::size(names) ? names[index] : "internal_error";
}

OcctPrismLayerOutcome meshOcctPrismLayers(const OcctModel& model, const OcctPrismLayerOptions& o,
                                        mesh::Mesh& destination) noexcept {
    OcctPrismLayerOutcome out;
    out.requestedLayers = o.layers;
    out.requestedCoreThickness = o.minimumCoreThickness;
    Work work{o};
    try {
        require(o.targetSize > 0 && std::isfinite(o.targetSize) && o.layers > 0 &&
            o.firstLayerThickness > 0 && std::isfinite(o.firstLayerThickness) &&
            o.growthRatio >= 1 && std::isfinite(o.growthRatio) && o.threads >= 1 && o.threads <= 1024 &&
            o.minimumCoreThickness >= 0 && std::isfinite(o.minimumCoreThickness) &&
            o.maximumChordError >= 0 && std::isfinite(o.maximumChordError) &&
            o.maximumRelativeVolumeError > 0 && o.maximumRelativeVolumeError < 1 &&
            !o.wallFaceTags.empty() && o.wallFaceTags.size() <= 6, Reason::InvalidRequest);
        work.tick(o.layers);
        const auto solids = model.solids();
        require(solids.size() == 1, Reason::UnsupportedBody);
        const int bodyTag = solids.front()->tag();
        const auto& faceIds = solids.front()->boundaryFaceTags();
        if (faceIds.size() == 10) {
            elbowLayers(model, *solids.front(), work, out, destination);
            return out;
        }
        require(o.wallFaceTags.size() <= 2, Reason::UnsupportedWallFace);
        if (faceIds.size() == 6) {
            planarLayers(model, *solids.front(), work, out, destination);
            return out;
        }
        require(faceIds.size() == 3 || faceIds.size() == 4, Reason::UnsupportedBody);

        NativeCadMeshOptions native;
        native.maximumValidationWork = std::min(o.maximumValidationWork, o.maximumWork);
        native.maximumPrimitiveWorkingBytes = o.maximumWorkingBytes;
        native.geometry.maximumNodes = o.maximumNodes;
        native.geometry.maximumCells = o.maximumCells;
        native.geometry.maximumOutputBytes = o.maximumOutputBytes;
        native.geometry.cancellation = o.cancellation;
        detail::WholeBodyPrimitive body;
        const auto recognized = nativeReason(detail::recognizeWholeBodyPrimitive(model, bodyTag, native, body),
                                             Reason::UnsupportedBody);
        require(recognized == Reason::None, recognized);
        work.tick(body.recognitionWork);
        const auto& shape = body.shape;
        const auto kind = shape.kind;
        require(kind == algo::PrimitiveKind::Cylinder || kind == algo::PrimitiveKind::Tube ||
                kind == algo::PrimitiveKind::Elbow, Reason::UnsupportedBody);

        std::array<bool, 5> selected{};
        std::vector<OcctPrismLayerPatchReport> patches;
        patches.reserve(o.wallFaceTags.size());
        std::array<OcctPrismLayerPatchReport*, 5> reports{};
        for (const int tag : o.wallFaceTags) {
            const auto found = std::find_if(body.faceTags.begin(), body.faceTags.end(),
                [tag](const auto& roleAndTag) { return roleAndTag.second == tag; });
            require(found != body.faceTags.end() && (found->first == 1 || found->first == 4),
                    Reason::UnsupportedWallFace);
            const auto role = static_cast<std::size_t>(found->first);
            require(!selected[role], Reason::InvalidRequest);
            selected[role] = true;
            auto& report = patches.emplace_back();
            report.faceTag = tag;
            reports[role] = &report;
        }

        const double roundoff = 256 * std::numeric_limits<double>::epsilon() *
            std::max({std::abs(shape.origin.x), std::abs(shape.origin.y), std::abs(shape.origin.z),
                      shape.radius, shape.height, shape.majorRadius});
        const auto coreAtDepth = [&](double thickness) {
            auto core = shape;
            if (selected[1])
                core.radius -= thickness;
            if (selected[4])
                core.innerRadius += thickness;
            return core;
        };
        if (kind == algo::PrimitiveKind::Tube) {
            out.minimumColumnGap = shape.radius - shape.innerRadius;
            out.gapFaces = {body.faceTags.at(1), body.faceTags.at(4)};
        }
        const auto hasCore = [&](const algo::PrimitiveShape& core) {
            const auto clearance = core.radius - core.innerRadius;
            return clearance > roundoff && meetsCoreMinimum(clearance, o.minimumCoreThickness, shape.radius - shape.innerRadius);
        };

        algo::LayerScheduleRequest layerRequest;
        layerRequest.wallLayers = o.layers;
        layerRequest.firstLayerThickness = o.firstLayerThickness;
        layerRequest.growthRatio = o.growthRatio;
        layerRequest.maximumAllowedGrowth = o.growthRatio;
        layerRequest.totalDepth = 0;
        layerRequest.maximumBytes = std::min(layerRequest.maximumBytes, o.maximumWorkingBytes);
        if (o.fitLayersToGap && (kind == algo::PrimitiveKind::Tube || o.minimumCoreThickness > 0)) {
            require(o.layers <= layerRequest.maximumLayers, Reason::BudgetExceeded);
            long double depth = 0, width = o.firstLayerThickness;
            layerRequest.wallLayers = 0;
            // Use the schedule planner's accumulation and the final core's
            // rounded radii so the fit and construction agree at the gap limit.
            while (layerRequest.wallLayers < o.layers) {
                work.tick();
                depth += width;
                if (!hasCore(coreAtDepth(static_cast<double>(depth))))
                    break;
                ++layerRequest.wallLayers;
                width *= o.growthRatio;
            }
            require(layerRequest.wallLayers > 0, Reason::LayersConsumeCore);
        }
        const auto schedule = algo::planLayerSchedule(layerRequest);
        require(schedule.reason != algo::LayerScheduleReason::AllocationFailed, Reason::AllocationFailed);
        require(schedule.reason != algo::LayerScheduleReason::LayerBudget &&
                schedule.reason != algo::LayerScheduleReason::ByteBudget, Reason::BudgetExceeded);
        require(schedule.planned, Reason::InvalidRequest);
        const auto coreShape = coreAtDepth(schedule.wallThickness);
        require(hasCore(coreShape), Reason::LayersConsumeCore);
        out.achievedCoreThickness = coreShape.radius - coreShape.innerRadius;
        for (auto& report : patches) {
            report.layers = schedule.wallLayers;
            report.minimumFirstLayerThickness = report.minimumTotalThickness = infinity;
            if (schedule.wallLayers > 1) {
                report.minimumGrowth = infinity;
                report.maximumGrowth = 0;
            }
        }

        const double chord = o.maximumChordError > 0 ? o.maximumChordError : .0025 * shape.radius;
        const double chordScale = shape.radius / coreShape.radius;
        require(chord > roundoff, Reason::GeometryTolerance);
        auto audit = o.auditLimits;
        audit.cellVolumes = {};
        if (o.cancellation)
            audit.cancellation = o.cancellation;
        algo::PrimitiveMeshingOptions coreOptions;
        coreOptions.targetSize = o.targetSize / chordScale;
        coreOptions.maximumChordError = (chord - roundoff) / chordScale;
        coreOptions.maximumRelativeVolumeError = o.maximumRelativeVolumeError;
        coreOptions.maximumNodes = std::min(o.maximumNodes, o.maximumWork - work.used);
        coreOptions.maximumCells = std::min(o.maximumCells, o.maximumWork - work.used);
        coreOptions.maximumOutputBytes = o.maximumOutputBytes;
        coreOptions.maximumWorkingBytes = o.maximumWorkingBytes;
        coreOptions.elements = algo::PrimitiveElements::Tet4;
        coreOptions.threads = o.threads;
        coreOptions.auditLimits = audit;
        coreOptions.cancellation = o.cancellation;
        mesh::Mesh core;
        const auto coreResult = algo::meshPrimitive(coreShape, coreOptions, core);
        require(coreResult.published, coreReason(coreResult.reason));
        work.tick(core.nodeCount());
        const auto offsetBytes = multiply(core.nodeCount(), sizeof(WallNode));
        require(add(coreResult.outputBytes, offsetBytes) <= o.maximumWorkingBytes, Reason::BudgetExceeded);
        std::vector<WallNode> nodes(core.nodeCount());
        const auto counts = indexWalls(core, selected, nodes, work);
        out.interfaceTriangles = counts.triangles;
        out.tet4 = coreResult.tet4s;
        out.prism6 = multiply(counts.triangles, schedule.wallLayers);
        out.chordErrorBound = coreResult.chordErrorBound * chordScale + roundoff;
        require(out.chordErrorBound <= chord, Reason::GeometryTolerance);

        const auto outputNodeCount = add(core.nodeCount(), multiply(counts.nodes, schedule.wallLayers));
        const auto capQuads = multiply(counts.ringEdges, schedule.wallLayers);
        const auto outputCellCount = add(core.cellCount(), add(out.prism6, capQuads));
        const auto connectivity = add(core.connectivityCount(), add(multiply(out.prism6, 6), multiply(capQuads, 4)));
        const auto outputBytes = meshBytes(outputNodeCount, outputCellCount, connectivity);
        require(outputNodeCount <= o.maximumNodes && outputCellCount <= o.maximumCells &&
                outputBytes <= o.maximumOutputBytes &&
                outputBytes <= (std::numeric_limits<std::size_t>::max)() &&
                outputNodeCount <= static_cast<std::uint64_t>((std::numeric_limits<Index>::max)()) &&
                connectivity <= static_cast<std::uint64_t>((std::numeric_limits<Index>::max)()),
                Reason::BudgetExceeded);
        require(add(add(coreResult.outputBytes, offsetBytes), outputBytes) <= o.maximumWorkingBytes &&
                multiply(outputBytes, 2) <= o.maximumWorkingBytes, Reason::BudgetExceeded);
        mesh::Mesh mixed;
        mixed.reserveAppend(outputNodeCount, outputCellCount, connectivity);
        emitColumns(shape, core, schedule, nodes, reports, mixed, work);
        double minimumPrismJacobian = infinity;
        out.meshVolume = emitCells(core, selected, nodes, schedule, mixed, minimumPrismJacobian, work);
        out.minimumPrismJacobianBound = minimumPrismJacobian;
        out.cadVolume = model.volume(bodyTag);
        require(out.cadVolume > 0 && std::isfinite(out.cadVolume) && std::isfinite(out.meshVolume),
                Reason::GeometryTolerance);
        out.relativeVolumeError = std::abs(out.meshVolume - out.cadVolume) / out.cadVolume;
        require(out.relativeVolumeError <= o.maximumRelativeVolumeError, Reason::GeometryTolerance);
        require(mixed.nodeCount() == static_cast<Index>(outputNodeCount) &&
                mixed.cellCount() == static_cast<Index>(outputCellCount) &&
                mixed.connectivityCount() == static_cast<Index>(connectivity), Reason::InvalidLayerGeometry);
        for (const auto& report : patches)
            require(report.maximumFirstLayerThickness > 0, Reason::InvalidLayerGeometry);

        // Release the core and column index before reserving audit or the CAD binding copy.
        mesh::Mesh{}.swap(core);
        std::vector<WallNode>{}.swap(nodes);
        audit.maximumTemporaryBytes = std::min(audit.maximumTemporaryBytes, o.maximumWorkingBytes - outputBytes);
        work.tick(outputCellCount);
        out.audit = mesh::auditLinearVolumeBoundary(mixed, audit);
        require(!out.audit.cancelled, Reason::Cancelled);
        require(!out.audit.budgetExceeded, Reason::BudgetExceeded);
        require(!out.audit.allocationFailed, Reason::AllocationFailed);
        require(out.audit.valid, Reason::BoundaryAuditFailed);
        checkExterior(mixed, add(out.audit.boundaryCells, capQuads), outputBytes, out.meshVolume, work, out);
        require(add(outputBytes, multiply(outputCellCount, sizeof(double))) <= o.maximumWorkingBytes,
                Reason::BudgetExceeded);
        out.quality = algo::analyzeMixedMeshQuality(mixed);
        require(!out.quality.allocationFailed, Reason::AllocationFailed);
        require(out.quality.valid, Reason::InvalidLayerGeometry);
        mesh::Mesh bound;
        const auto validation = nativeReason(detail::bindWholeBodyPrimitive(model, bodyTag, native, chord,
            body, mixed, bound), Reason::GeometryTolerance);
        require(validation == Reason::None, validation);
        work.tick();
        destination.swap(bound);
        out.patches.swap(patches);
        out.layersReduced = schedule.wallLayers < o.layers;
        out.reason = Reason::None;
        out.published = true;
        out.destinationUnchanged = false;
    } catch (const Refusal& refusal) {
        out.reason = refusal.reason;
    } catch (const std::bad_alloc&) {
        out.reason = Reason::AllocationFailed;
    } catch (...) {
        out.reason = Reason::InternalError;
    }
    return out;
}

} // namespace paacs::geo
