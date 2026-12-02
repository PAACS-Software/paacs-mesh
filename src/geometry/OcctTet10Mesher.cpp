// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctTet10Mesher.hpp"

#include "paacs/algo/Tet10FastCertificate.hpp"
#include "paacs/algo/Tet10JacobianCertificate.hpp"
#include "paacs/geometry/CadBoundaryExport.hpp"
#include "paacs/geometry/OcctBoundary.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <Standard_Failure.hxx>
#include <Standard_OutOfMemory.hxx>
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <new>
#include <numeric>
#include <span>
#include <vector>

namespace paacs::geo {
namespace {

using Clock = std::chrono::steady_clock;
using Reason = NativeCadMeshReason;
using Type = mesh::CellType;
using Edge = std::array<Index, 2>;

struct Stop {
    Reason reason;
    const char* diagnostic;
};

void require(bool accepted, Reason reason, const char* diagnostic) {
    if (!accepted)
        throw Stop{reason, diagnostic};
}

constexpr auto indexLimit = std::uint64_t((std::numeric_limits<Index>::max)());
constexpr auto sizeLimit = (std::numeric_limits<std::size_t>::max)();
constexpr auto nodeWidth = sizeof(Vec3) + sizeof(mesh::Classification);

void consume(std::uint64_t& remaining, std::uint64_t count, std::uint64_t width) {
    require(count <= remaining / width && count <= sizeLimit / width,
            Reason::BudgetExceeded, "quadratic_storage_budget");
    remaining -= count * width;
}

void consumeMesh(std::uint64_t& remaining, std::uint64_t nodes, std::uint64_t cells,
                 std::uint64_t connectivity) {
    consume(remaining, nodes, nodeWidth);
    consume(remaining, cells, sizeof(mesh::Cell));
    consume(remaining, connectivity, sizeof(Index));
}

struct Context {
    const NativeCadMeshOptions& options;
    NativeCadTet10Report& report;
    std::uint64_t remainingWork;

    void tick(std::uint64_t amount = 1) {
        require(!options.geometry.cancellation ||
                    !options.geometry.cancellation->load(std::memory_order_relaxed),
                Reason::Cancelled, "cancelled");
        require(amount <= remainingWork, Reason::BudgetExceeded, "quadratic_work_budget");
        remainingWork -= amount;
        report.work += amount;
    }

    void sortWork(std::uint64_t count) {
        const auto levels = std::max<std::uint64_t>(1, std::bit_width(count));
        require(count <= remainingWork / levels, Reason::BudgetExceeded, "quadratic_work_budget");
        tick(count * levels);
    }
};

Edge edgeKey(Index a, Index b) {
    return {std::min(a, b), std::max(a, b)};
}

bool finite(Vec3 p) {
    return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z);
}

double distance(Vec3 a, Vec3 b) {
    return std::hypot(a.x - b.x, a.y - b.y, a.z - b.z);
}

struct CurveSegment {
    Edge corners;
    int tag;
    double midpointParameter;
};

std::vector<CurveSegment> curveSegments(const OcctModel& model, int solidTag,
                                       const mesh::Mesh& source, std::uint64_t triangles,
                                       std::uint64_t workingBytes, double chordLimit,
                                       Context& context) {
    const auto nodeCount = std::uint64_t(source.nodeCount());
    const auto boundaryNodeLimit = std::min(nodeCount, triangles * 3);
    consume(workingBytes, nodeCount, sizeof(Index));
    consume(workingBytes, boundaryNodeLimit, sizeof(Index));
    consumeMesh(workingBytes, boundaryNodeLimit, triangles, triangles * 3);
    consume(workingBytes, triangles * 3, sizeof(CurveSegment));
    std::vector<Index> mapped(static_cast<std::size_t>(nodeCount), kInvalidIndex);
    std::vector<Index> originals;
    originals.reserve(static_cast<std::size_t>(boundaryNodeLimit));
    mesh::Mesh boundary;
    boundary.reserveAppend(boundaryNodeLimit, triangles, triangles * 3);
    for (Index cell = 0; cell < source.cellCount(); ++cell) {
        context.tick();
        if (source.cell(cell).type != Type::Tri3)
            continue;
        std::array<Index, 3> ids{};
        for (unsigned j = 0; j < ids.size(); ++j) {
            const Index original = source.cellNodes(cell)[j];
            auto& target = mapped[std::size_t(original)];
            if (target == kInvalidIndex) {
                target = boundary.addNode(source.node(original), source.nodeClass(original));
                originals.push_back(original);
            }
            ids[j] = target;
        }
        boundary.addCell(Type::Tri3, ids, source.cell(cell).onEntity);
    }

    CadBoundaryEdgeOptions options;
    options.maximumNodes = boundaryNodeLimit;
    options.maximumTriangles = triangles;
    options.maximumSegments = triangles * 3;
    options.maximumWorkingBytes = workingBytes;
    options.maximumOutputBytes = workingBytes;
    options.maximumWork = context.remainingWork;
    options.maximumSeconds = 86400;
    options.maximumChordError = chordLimit;
    options.cancellation = context.options.geometry.cancellation;
    mesh::Mesh lines;
    const auto exported = exportCadBoundaryEdges(model, solidTag, boundary, options, lines);
    context.tick(exported.work);
    const auto diagnostic = cadBoundaryEdgeReasonName(exported.reason);
    switch (exported.reason) {
    case CadBoundaryEdgeReason::BudgetExceeded:
        throw Stop{Reason::BudgetExceeded, diagnostic};
    case CadBoundaryEdgeReason::Cancelled:
        throw Stop{Reason::Cancelled, diagnostic};
    case CadBoundaryEdgeReason::AllocationFailed:
        throw Stop{Reason::AllocationFailed, diagnostic};
    default:
        require(exported.complete, Reason::GeometryError, diagnostic);
    }

    std::vector<CurveSegment> result;
    result.reserve(static_cast<std::size_t>(exported.segments));
    for (const auto& edge : exported.edges) {
        if (edge.degenerated)
            continue;
        for (std::size_t j = 1; j < edge.naturalNodeOrder.size(); ++j) {
            context.tick();
            const auto a = originals[std::size_t(edge.naturalNodeOrder[j - 1])];
            const auto b = originals[std::size_t(edge.naturalNodeOrder[j])];
            result.push_back({edgeKey(a, b), edge.edgeTag,
                std::midpoint(edge.naturalParameters[j - 1], edge.naturalParameters[j])});
        }
    }
    context.sortWork(result.size());
    std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
        return a.corners < b.corners;
    });
    return result;
}

struct EdgeUse {
    Edge corners;
    std::size_t slot;
    int faceTag;
};

void addEdgeUses(const mesh::Mesh& source, std::vector<EdgeUse>& uses, Context& context) {
    for (Index i = 0; i < source.cellCount(); ++i) {
        context.tick();
        const auto& cell = source.cell(i);
        const auto* corners = source.cellNodes(i);
        const bool volume = cell.type == Type::Tet4;
        const auto& traits = topo::traits(volume ? topo::ElementType::Tet10 : topo::ElementType::Tri6);
        const std::span<const topo::LocalEdge> localEdges(traits.edges, traits.edgeCount);
        for (const auto edge : localEdges)
            uses.push_back({edgeKey(corners[edge.a], corners[edge.b]), uses.size(),
                            volume ? -1 : cell.onEntity.tag});
    }
    context.sortWork(uses.size());
    std::sort(uses.begin(), uses.end(), [](const auto& a, const auto& b) {
        return a.corners < b.corners;
    });
}

Vec3 placeMidside(const OcctModel& model, NativeCadTet10Geometry geometry,
                  mesh::Classification classification, const CurveSegment* curve,
                  Vec3 midpoint, double chordLimit, Context& context) {
    if (geometry == NativeCadTet10Geometry::Straight || classification.dim == 3)
        return midpoint;
    context.tick();
    Vec3 position;
    if (curve) {
        position = model.edge(curve->tag)->pointAt(curve->midpointParameter);
    } else {
        Vec2 uv;
        require(model.face(classification.tag)->projectPoint(midpoint, uv, position),
                Reason::GeometryError, "trimmed_midside_projection_failed");
    }
    const double displacement = distance(position, midpoint);
    const double tolerance = model.tolerance(classification.dim, classification.tag);
    require(finite(position) && displacement <= chordLimit + tolerance,
            Reason::GeometryError, "quadratic_midside_displacement");
    context.report.maximumMidsideDisplacement =
        std::max(context.report.maximumMidsideDisplacement, displacement);
    ++context.report.projectedMidsideNodes;
    return position;
}

// The determinant of a quadratic tetrahedron's Jacobian is cubic. This is a
// five-point degree-three integral over the reference tetrahedron. Translating
// the coordinates before evaluating preserves precision for placed parts.
double quadraticVolume(const std::array<Vec3, 10>& points) {
    std::array<Vec3, 10> p{};
    for (std::size_t i = 1; i < p.size(); ++i)
        p[i] = points[i] - points[0];
    const std::array<Vec3, 4> gradients{{{-1, -1, -1}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const auto& traits = topo::traits(topo::ElementType::Tet10);
    double sum = 0;
    for (unsigned q = 0; q < 5; ++q) {
        std::array<double, 4> b;
        b.fill(q ? 1. / 6 : .25);
        if (q)
            b[q - 1] = .5;
        std::array<Vec3, 3> columns{p[1], p[2], p[3]};
        for (unsigned e = 0; e < 6; ++e) {
            const auto [a, c] = traits.edges[e];
            const auto delta = (p[4 + e] - (p[a] + p[c]) * .5) * 4.;
            const auto gradient = gradients[c] * b[a] + gradients[a] * b[c];
            columns[0] = columns[0] + delta * gradient.x;
            columns[1] = columns[1] + delta * gradient.y;
            columns[2] = columns[2] + delta * gradient.z;
        }
        sum += (q ? .45 : -.8) * columns[0].dot(columns[1].cross(columns[2]));
    }
    return sum / 6;
}

void certify(const std::array<Vec3, 10>& points, Context& context) {
    if (algo::positiveTet10JacobianFast(points))
        return;
    const algo::Tet10CertificatePolicy policy{
        .maxDepth = 6, .maxVisitedSubcells = 1024, .maxCoefficientTests = 20'480,
        .maxWorkUnits = std::min<std::uint64_t>(context.remainingWork, 1'000'000)
    };
    require(policy.maxWorkUnits > 0, Reason::BudgetExceeded, "quadratic_work_budget");
    const auto proof = algo::certifyTet10Jacobian(points, policy);
    context.tick(proof.metrics.workUnits);
    using Status = algo::Tet10CertificateStatus;
    require(proof.status != Status::AllocationFailed, Reason::AllocationFailed,
            "quadratic_certificate_allocation");
    require(proof.status != Status::IncompleteWork, Reason::BudgetExceeded, "quadratic_work_budget");
    require(proof.status != Status::Nonpositive, Reason::GeometryError, "nonpositive_tet10_jacobian");
    require(proof.status == Status::Certified, Reason::GeometryError, "tet10_jacobian_unresolved");
}

Vec3 surfacePoint(const std::array<Vec3, 6>& points, const std::array<double, 3>& b) {
    auto result = points[0];
    for (unsigned i = 1; i < 3; ++i)
        result = result + (points[i] - points[0]) * (b[i] * (2 * b[i] - 1));
    for (unsigned i = 0; i < 3; ++i)
        result = result + (points[3 + i] - points[0]) * (4 * b[i] * b[(i + 1) % 3]);
    return result;
}

void checkSurface(const OcctModel& model, int faceTag, const std::array<Vec3, 6>& points,
                  double chordLimit, Context& context) {
    constexpr std::array<std::array<double, 3>, 4> samples{{
        {1. / 3, 1. / 3, 1. / 3}, {.75, .25, 0}, {0, .75, .25}, {.25, 0, .75}
    }};
    const auto* face = model.face(faceTag);
    const double tolerance = chordLimit + model.tolerance(2, faceTag);
    for (const auto& b : samples) {
        context.tick();
        const auto point = surfacePoint(points, b);
        Vec2 uv;
        Vec3 closest;
        if (!face->projectPoint(point, uv, closest) || distance(closest, point) > tolerance) {
            context.tick();
            require(closestPointOnOcctFace(model, faceTag, point, closest),
                    Reason::GeometryError, "quadratic_trimmed_face_distance_failed");
        }
        const auto error = distance(closest, point);
        require(std::isfinite(error) && error <= tolerance,
                Reason::GeometryError, "quadratic_cad_chord_error");
        context.report.maximumBoundarySampleError =
            std::max(context.report.maximumBoundarySampleError, error);
    }
}

void elevate(const OcctModel& model, const mesh::Mesh& source, const NativeCadBodyMeshReport& body,
             mesh::Mesh& output, Context& context) {
    auto& report = context.report;
    const auto tets = std::uint64_t(source.countCells(Type::Tet4));
    const auto triangles = std::uint64_t(source.countCells(Type::Tri3));
    const auto cells = std::uint64_t(source.cellCount());
    const auto corners = std::uint64_t(source.nodeCount());
    require(tets > 0 && triangles > 0 && tets + triangles == cells,
            Reason::UnsupportedBody, "quadratic_source_must_be_tet4_tri3");
    require(tets <= indexLimit / 10 && triangles <= (indexLimit - tets * 10) / 6,
            Reason::BudgetExceeded, "quadratic_connectivity_budget");
    const auto connectivity = tets * 10 + triangles * 6;
    const auto edgeCount = tets * 6 + triangles * 3;
    auto workingBytes = context.options.maximumPrimitiveWorkingBytes;
    consumeMesh(workingBytes, corners, cells, source.connectivityCount());
    const double chordLimit = std::max({body.effectiveMaximumChordError.value_or(0.),
                                        body.surfaceChordErrorLimit, 1e-7}) * 1.01;
    if (report.geometry == NativeCadTet10Geometry::Straight)
        report.maximumBoundarySampleError = body.maximumBoundarySampleError;
    auto curves = curveSegments(model, body.solidTag, source, triangles,
                                workingBytes, chordLimit, context);
    consume(workingBytes, curves.capacity(), sizeof(CurveSegment));
    consume(workingBytes, edgeCount, sizeof(EdgeUse) + sizeof(Index));
    std::vector<EdgeUse> uses;
    uses.reserve(static_cast<std::size_t>(edgeCount));
    addEdgeUses(source, uses, context);
    std::uint64_t unique = 1;
    for (std::size_t i = 1; i < uses.size(); ++i) {
        context.tick();
        unique += uses[i].corners != uses[i - 1].corners;
    }
    require(unique <= indexLimit - corners && corners + unique <= context.options.geometry.maximumNodes,
            Reason::BudgetExceeded, "quadratic_node_budget");
    auto outputBytes = context.options.geometry.maximumOutputBytes;
    consumeMesh(outputBytes, corners + unique, cells, connectivity);
    consumeMesh(workingBytes, corners + unique, cells, connectivity);

    output.reserveAppend(corners + unique, cells, connectivity);
    for (Index i = 0; i < source.nodeCount(); ++i) {
        context.tick();
        output.addNode(source.node(i), source.nodeClass(i));
    }

    std::vector<Index> binding(uses.size());
    auto curve = curves.begin();
    for (std::size_t start = 0; start < uses.size();) {
        const auto key = uses[start].corners;
        const auto [a, b] = key;
        std::size_t end = start;
        std::array<int, 2> faces{-1, -1};
        unsigned boundaryUses = 0;
        while (end < uses.size() && uses[end].corners == key) {
            context.tick();
            if (uses[end].faceTag >= 0) {
                require(boundaryUses < faces.size(), Reason::GeometryError, "quadratic_nonmanifold_edge");
                faces[boundaryUses++] = uses[end].faceTag;
            }
            ++end;
        }
        require(boundaryUses != 1, Reason::GeometryError, "quadratic_boundary_edge_incidence");
        const CurveSegment* segment = nullptr;
        if (curve != curves.end() && curve->corners == key)
            segment = &*curve++;
        require(!segment || boundaryUses == 2, Reason::GeometryError, "quadratic_curve_edge_incidence");
        require(faces[0] == faces[1] || segment, Reason::GeometryError, "quadratic_missing_curve_owner");
        const mesh::Classification classification = segment ? mesh::Classification{1, segment->tag}
            : boundaryUses ? mesh::Classification{2, faces[0]} : mesh::Classification{3, body.solidTag};
        const auto p = source.node(a), q = source.node(b);
        const Vec3 midpoint{std::midpoint(p.x, q.x), std::midpoint(p.y, q.y), std::midpoint(p.z, q.z)};
        const auto position = placeMidside(model, report.geometry, classification, segment,
                                           midpoint, chordLimit, context);
        const auto id = output.addNode(position, classification);
        for (std::size_t i = start; i < end; ++i)
            binding[uses[i].slot] = id;
        start = end;
    }
    require(curve == curves.end(), Reason::GeometryError, "quadratic_unused_curve_owner");
    report.midsideNodes = unique;

    long double volume = 0;
    std::size_t offset = 0;
    for (Index i = 0; i < source.cellCount(); ++i) {
        context.tick();
        report.failedCell = i;
        const auto& cell = source.cell(i);
        const auto* ids = source.cellNodes(i);
        if (cell.type == Type::Tet4) {
            std::array<Index, 10> elevated{};
            std::copy_n(ids, 4, elevated.begin());
            std::copy_n(binding.data() + offset, 6, elevated.begin() + 4);
            std::array<Vec3, 10> points;
            std::transform(elevated.begin(), elevated.end(), points.begin(),
                           [&](Index id) { return output.node(id); });
            certify(points, context);
            const double measured = quadraticVolume(points);
            require(std::isfinite(measured) && measured > 0,
                    Reason::GeometryError, "quadratic_volume_invalid");
            volume += measured;
            output.addCell(Type::Tet10, elevated, cell.onEntity);
            ++report.certifiedCells;
            offset += 6;
        } else {
            std::array<Index, 6> elevated{};
            std::copy_n(ids, 3, elevated.begin());
            std::copy_n(binding.data() + offset, 3, elevated.begin() + 3);
            if (report.geometry == NativeCadTet10Geometry::Curved) {
                std::array<Vec3, 6> points;
                std::transform(elevated.begin(), elevated.end(), points.begin(),
                               [&](Index id) { return output.node(id); });
                checkSurface(model, cell.onEntity.tag, points, chordLimit, context);
            }
            output.addCell(Type::Tri6, elevated, cell.onEntity);
            ++report.boundaryTriangles;
            offset += 3;
        }
    }
    report.failedCell = kInvalidIndex;
    report.meshVolume = static_cast<double>(volume);
    report.relativeVolumeError = std::abs(report.meshVolume - body.cadVolume) / body.cadVolume;
    require(std::isfinite(report.relativeVolumeError) &&
                report.relativeVolumeError <= context.options.maximumRelativeVolumeError,
            Reason::GeometryError, "quadratic_volume_error");
}

} // namespace

NativeCadMeshOutcome meshNativeCadTet10(const OcctModel& model, const NativeCadMeshOptions& options,
                                        NativeCadTet10Geometry geometry,
                                        mesh::Mesh& destination) noexcept {
    const auto begun = Clock::now();
    auto stageBegun = begun;
    int stageSolidTag = -1;
    NativeCadMeshOutcome result;
    result.tet10.emplace().geometry = geometry;
    try {
        require(geometry == NativeCadTet10Geometry::Straight ||
                    geometry == NativeCadTet10Geometry::Curved,
                Reason::InvalidRequest, "invalid_tet10_geometry");
        require(options.elements == algo::PrimitiveElements::Tet4,
                Reason::UnsupportedControl, "tet10_requires_tet4_source");
        require(model.solids().size() == 1, Reason::UnsupportedBody, "tet10_requires_one_original_solid");
        mesh::Mesh source;
        result = meshNativeCad(model, options, source);
        result.tet10.emplace().geometry = geometry;
        if (!result.published) {
            result.tet10->diagnostic = "tet4_source_refused";
            return result;
        }
        stageBegun = Clock::now();
        result.published = false;
        result.destinationUnchanged = true;
        const auto ceiling = std::min(options.maximumValidationWork, options.geometry.maximumMeshingWork);
        require(result.validationWork <= ceiling, Reason::BudgetExceeded, "quadratic_work_budget");
        require(result.audit.complete && result.audit.valid && result.bodies.size() == 1,
                Reason::MeshingFailed, "quadratic_source_audit_failed");
        stageSolidTag = result.bodies.front().solidTag;
        if (options.stageObserver)
            options.stageObserver({"tet10_elevation", "begin", stageSolidTag, true});
        Context context{options, *result.tet10, ceiling - result.validationWork};
        mesh::Mesh candidate;
        elevate(model, source, result.bodies.front(), candidate, context);
        context.tick();
        destination.swap(candidate);
        result.published = true;
        result.destinationUnchanged = false;
        result.reason = Reason::None;
        result.tet10->diagnostic = "certified";
    } catch (const Stop& stop) {
        result.reason = stop.reason;
        result.tet10->diagnostic = stop.diagnostic;
    } catch (const Standard_OutOfMemory&) {
        result.reason = Reason::AllocationFailed;
        result.tet10->diagnostic = "quadratic_allocation";
    } catch (const std::bad_alloc&) {
        result.reason = Reason::AllocationFailed;
        result.tet10->diagnostic = "quadratic_allocation";
    } catch (const Standard_Failure&) {
        result.reason = Reason::GeometryError;
        result.tet10->diagnostic = "quadratic_cad_kernel_failure";
    } catch (...) {
        result.reason = Reason::InternalError;
        result.tet10->diagnostic = "quadratic_internal_error";
    }
    result.tet10->seconds = std::chrono::duration<double>(Clock::now() - stageBegun).count();
    result.validationWork += result.tet10->work;
    result.totalSeconds = std::chrono::duration<double>(Clock::now() - begun).count();
    if (stageSolidTag >= 0 && options.stageObserver)
        options.stageObserver({"tet10_elevation", result.tet10->diagnostic, stageSolidTag, false});
    return result;
}

} // namespace paacs::geo
