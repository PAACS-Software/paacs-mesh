// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctPrismLayerMesher.hpp"
#include "OcctPrimitiveRecognition.hpp"
#include "OcctStarMesher.hpp"
#include "paacs/algo/LayeredPatchMesher.hpp"
#include "paacs/mesh/Prism6Jacobian.hpp"
#include "paacs/predicates/Predicates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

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
                   double meshVolume, Work& work, OcctPrismLayerOutcome& out) {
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
    limits.maximumWork = o.maximumWork - work.used;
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
    Work work{o};
    try {
        require(o.targetSize > 0 && std::isfinite(o.targetSize) && o.layers > 0 &&
            o.firstLayerThickness > 0 && std::isfinite(o.firstLayerThickness) &&
            o.growthRatio >= 1 && std::isfinite(o.growthRatio) && o.threads >= 1 && o.threads <= 1024 &&
            o.maximumChordError >= 0 && std::isfinite(o.maximumChordError) &&
            o.maximumRelativeVolumeError > 0 && o.maximumRelativeVolumeError < 1 &&
            !o.wallFaceTags.empty() && o.wallFaceTags.size() <= 2, Reason::InvalidRequest);
        work.tick(o.layers);
        const auto solids = model.solids();
        require(solids.size() == 1, Reason::UnsupportedBody);
        const int bodyTag = solids.front()->tag();
        const auto& faceIds = solids.front()->boundaryFaceTags();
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
        const auto hasCore = [roundoff](const algo::PrimitiveShape& core) {
            return core.radius - core.innerRadius > roundoff;
        };

        algo::LayerScheduleRequest layerRequest;
        layerRequest.wallLayers = o.layers;
        layerRequest.firstLayerThickness = o.firstLayerThickness;
        layerRequest.growthRatio = o.growthRatio;
        layerRequest.maximumAllowedGrowth = o.growthRatio;
        layerRequest.totalDepth = 0;
        layerRequest.maximumBytes = std::min(layerRequest.maximumBytes, o.maximumWorkingBytes);
        if (o.fitLayersToGap && kind == algo::PrimitiveKind::Tube) {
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
