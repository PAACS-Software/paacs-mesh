// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/VolumeMeshQualification.hpp"

#include "paacs/algo/MixedMeshQuality.hpp"
#include "paacs/mesh/Hex8Jacobian.hpp"
#include "paacs/mesh/LinearVolumeAudit.hpp"
#include "paacs/mesh/Prism6Jacobian.hpp"
#include "paacs/mesh/Pyramid5Jacobian.hpp"
#include "paacs/mesh/QuadraticVolumeAudit.hpp"
#include "paacs/mesh/Tet4Jacobian.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <new>
#include <vector>

namespace paacs::mesh {
namespace {

using Reason = VolumeQualificationReason;

struct Cancelled {};
void poll(const VolumeQualificationLimits& limits) {
    if (limits.cancellation && limits.cancellation->load(std::memory_order_relaxed))
        throw Cancelled{};
}

void flagCell(VolumeQualification& result, Index id) noexcept {
    if (result.firstFailingCell == kInvalidIndex || id < result.firstFailingCell)
        result.firstFailingCell = id;
}

template<std::size_t N>
std::array<Vec3, N> coordinates(const Mesh& mesh, const Index* ids) {
    std::array<Vec3, N> result{};
    for (std::size_t i = 0; i < N; ++i) result[i] = mesh.node(ids[i]);
    return result;
}

bool certifyLinearCell(const Mesh& mesh, Index id) {
    const auto* ids = mesh.cellNodes(id);
    switch (mesh.cell(id).type) {
        case CellType::Tet4: return positiveTet4Jacobian(coordinates<4>(mesh, ids));
        case CellType::Prism6: return certifyPrism6Jacobian(coordinates<6>(mesh, ids)).certified;
        case CellType::Pyramid5: return positivePyramid5Jacobian(coordinates<5>(mesh, ids));
        case CellType::Hex8: return positiveHex8Jacobian(coordinates<8>(mesh, ids));
        default: return false;
    }
}

bool validClassification(Classification value, int maximum, bool cell) noexcept {
    if (value.dim < -1 || value.dim > maximum || value.tag < -1) return false;
    return !cell || value.dim == -1 || value.dim == maximum;
}

bool checkLinearConnectivity(const Mesh& mesh, const VolumeQualificationLimits& limits,
                             VolumeQualification& result) {
    if (static_cast<std::uint64_t>(mesh.nodeCount()) > limits.maximumTemporaryBytes) {
        result.reason = Reason::BudgetExceeded;
        return false;
    }
    std::vector<std::uint8_t> used(static_cast<std::size_t>(mesh.nodeCount()));
    for (Index i = 0; i < mesh.nodeCount(); ++i) {
        if ((i & 4095) == 0) poll(limits);
        const auto& p = mesh.node(i);
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) ++result.nonfiniteNodes;
        if (!validClassification(mesh.nodeClass(i), 3, false)) ++result.invalidClassification;
    }
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        if ((i & 4095) == 0) poll(limits);
        const auto& cell = mesh.cell(i);
        topo::ElementType type{};
        if (!topo::elementTypeOf(cell.type, type)) {
            ++result.unsupportedCells;
            flagCell(result, i);
            continue;
        }
        const auto& traits = topo::traits(type);
        if (!validClassification(cell.onEntity, traits.dimension, true)) {
            ++result.invalidClassification;
            flagCell(result, i);
        }
        const auto width = static_cast<Index>(traits.nodeCount);
        bool bad = cell.first < 0 || cell.first > mesh.connectivityCount() ||
                   width > mesh.connectivityCount() - cell.first;
        if (!bad) {
            const auto* ids = mesh.cellNodes(i);
            for (Index k = 0; k < width; ++k) {
                if (ids[k] < 0 || ids[k] >= mesh.nodeCount()) {
                    bad = true;
                    continue;
                }
                if (std::find(ids, ids + k, ids[k]) != ids + k) bad = true;
                used[static_cast<std::size_t>(ids[k])] = 1;
            }
        }
        if (bad) {
            ++result.invalidConnectivity;
            flagCell(result, i);
        }
    }
    result.unusedNodes = static_cast<std::uint64_t>(std::count(used.begin(), used.end(), 0));
    if (result.invalidConnectivity || result.invalidClassification ||
        result.nonfiniteNodes || result.unusedNodes || result.unsupportedCells) {
        result.complete = true;
        result.reason = Reason::InvalidConnectivity;
        return false;
    }
    return true;
}

void qualifyLinear(const Mesh& mesh, const VolumeQualificationLimits& limits, VolumeQualification& result) {
    if (!checkLinearConnectivity(mesh, limits, result)) return;
    LinearVolumeAuditLimits topologyLimits;
    topologyLimits.maximumTemporaryBytes = limits.maximumTemporaryBytes;
    topologyLimits.maximumFaceUses = limits.maximumIncidences;
    topologyLimits.cancellation = limits.cancellation;
    topologyLimits.collectBodyInterfaces = limits.collectBodyInterfaces;
    auto audit = auditLinearVolumeBoundary(mesh, topologyLimits);
    result.bodyInterfacesMeasured = audit.bodyInterfacesMeasured;
    result.bodyInterfaces = std::move(audit.bodyInterfaces);
    result.boundaryCompared = limits.requireBoundary || audit.boundaryCells > 0;
    result.boundaryCells = audit.boundaryCells;
    result.interiorFaces = audit.interiorFaces;
    result.exteriorFaces = audit.exteriorFaces;
    result.missingBoundary = result.boundaryCompared ? audit.missingBoundary : 0;
    result.unexpectedBoundary = audit.unexpectedBoundary;
    result.duplicateBoundary = audit.duplicateBoundary;
    result.nonmanifoldFaces = audit.nonmanifoldFaces;
    result.inconsistentOrientation = audit.inconsistentOrientation;
    result.invalidConnectivity = audit.invalidConnectivity;
    result.nonfiniteNodes = audit.nonfiniteNodes;
    result.unsupportedCells = audit.unsupportedCells;
    if (!audit.complete) {
        if (audit.budgetExceeded) result.reason = Reason::BudgetExceeded;
        else if (audit.cancelled) result.reason = Reason::Cancelled;
        else if (audit.allocationFailed) result.reason = Reason::AllocationFailed;
        return;
    }
    result.topologyValid = audit.volumeCells > 0 && !result.missingBoundary &&
        !result.unexpectedBoundary && !result.duplicateBoundary && !result.nonmanifoldFaces &&
        !result.inconsistentOrientation && !result.invalidConnectivity &&
        !result.nonfiniteNodes && !result.unsupportedCells;
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        if ((i & 255) == 0) poll(limits);
        topo::ElementType type{};
        if (!topo::elementTypeOf(mesh.cell(i).type, type) || topo::traits(type).dimension != 3)
            continue;
        if (certifyLinearCell(mesh, i)) ++result.certifiedCells;
        else {
            ++result.uncertifiedCells;
            if (mesh.cell(i).type == CellType::Tet4) ++result.uncertifiedTet4;
            flagCell(result, i);
        }
    }
    // The subtet statistic is supplemental and is only evaluated once the
    // element maps are certified. A valid warped map may lack this statistic.
    if (result.uncertifiedCells == 0 && static_cast<std::uint64_t>(mesh.cellCount()) <=
        limits.maximumTemporaryBytes / sizeof(double)) {
        const auto shape = algo::analyzeMixedMeshQuality(mesh);
        result.shapeQualityAvailable = shape.complete && shape.valid;
        if (result.shapeQualityAvailable) result.minimumShapeQuality = shape.minimumQuality;
    }
    poll(limits);
    result.complete = true;
}

void qualifyQuadratic(const Mesh& mesh, const VolumeQualificationLimits& limits, VolumeQualification& result) {
    QuadraticVolumeAuditLimits input;
    input.maximumTemporaryBytes = limits.maximumTemporaryBytes;
    input.maximumIncidences = limits.maximumIncidences;
    input.maximumJacobianChecks = limits.maximumJacobianChecks;
    input.requireBoundary = limits.requireBoundary;
    input.cancellation = limits.cancellation;
    const auto audit = auditQuadraticVolume(mesh, input);
    result.complete = audit.complete;
    result.boundaryCompared = limits.requireBoundary || audit.boundaryCells > 0;
    result.boundaryCells = audit.boundaryCells;
    result.interiorFaces = audit.interiorFaces;
    result.exteriorFaces = audit.exteriorFaces;
    result.missingBoundary = audit.missingBoundary;
    result.unexpectedBoundary = audit.unexpectedBoundary;
    result.duplicateBoundary = audit.duplicateBoundary;
    result.nonmanifoldFaces = audit.nonmanifoldFaces;
    result.inconsistentOrientation = audit.inconsistentOrientation;
    result.nonconformingEdges = audit.nonconformingEdges;
    result.nonconformingFaces = audit.nonconformingFaces;
    result.nonconformingNodes = audit.nonconformingNodes;
    result.invalidConnectivity = audit.invalidConnectivity;
    result.invalidClassification = audit.invalidClassification;
    result.nonfiniteNodes = audit.nonfiniteNodes;
    result.unusedNodes = audit.unusedNodes;
    result.unsupportedCells = audit.unsupportedCells;
    result.certifiedCells = audit.certifiedCells;
    result.uncertifiedTet10 = audit.uncertifiedTet10;
    result.uncertifiedHex27 = audit.uncertifiedHex27;
    result.uncertifiedCells = audit.uncertifiedTet10 + audit.uncertifiedHex27;
    result.firstFailingCell = audit.firstFailingCell;
    result.topologyValid = audit.complete && !audit.missingBoundary &&
        !audit.unexpectedBoundary && !audit.duplicateBoundary && !audit.nonmanifoldFaces &&
        !audit.inconsistentOrientation && !audit.nonconformingEdges && !audit.nonconformingFaces &&
        !audit.nonconformingNodes &&
        !audit.invalidConnectivity && !audit.invalidClassification && !audit.nonfiniteNodes &&
        !audit.unusedNodes && !audit.unsupportedCells;
    if (audit.budgetExceeded) result.reason = Reason::BudgetExceeded;
    else if (audit.cancelled) result.reason = Reason::Cancelled;
    else if (audit.allocationFailed) result.reason = Reason::AllocationFailed;
}

} // namespace

VolumeQualification qualifyVolumeMesh(const Mesh& mesh, const VolumeQualificationLimits& limits) noexcept {
    VolumeQualification result;
    try {
        for (Index i = 0; i < mesh.cellCount(); ++i) {
            if ((i & 4095) == 0) poll(limits);
            switch (mesh.cell(i).type) {
                case CellType::Tet4: ++result.tet4; break;
                case CellType::Tet10: ++result.tet10; break;
                case CellType::Prism6: ++result.prism6; break;
                case CellType::Pyramid5: ++result.pyramid5; break;
                case CellType::Hex8: ++result.hex8; break;
                case CellType::Hex27: ++result.hex27; break;
                default: break;
            }
        }
        const auto linear = result.tet4 + result.prism6 + result.pyramid5 + result.hex8;
        const auto quadratic = result.tet10 + result.hex27;
        if (linear == 0 && quadratic == 0) {
            result.complete = true;
            result.reason = Reason::NoVolume;
        } else if (linear && quadratic) {
            result.complete = true;
            result.reason = Reason::UnsupportedCombination;
        } else if (linear + quadratic > limits.maximumJacobianChecks ||
                   static_cast<std::uint64_t>(mesh.cellCount()) > limits.maximumIncidences) {
            result.reason = Reason::BudgetExceeded;
        } else {
            if (quadratic) qualifyQuadratic(mesh, limits, result);
            else qualifyLinear(mesh, limits, result);
            if (!result.complete) return result;
            if (result.invalidConnectivity || result.invalidClassification ||
                result.nonfiniteNodes || result.unusedNodes || result.unsupportedCells)
                result.reason = Reason::InvalidConnectivity;
            else if (!result.topologyValid) result.reason = Reason::InvalidTopology;
            else if (result.certifiedCells != linear + quadratic)
                result.reason = Reason::UncertifiedJacobian;
            else {
                result.valid = true;
                result.reason = Reason::None;
            }
        }
    } catch (const Cancelled&) {
        result.reason = Reason::Cancelled;
    } catch (const std::bad_alloc&) {
        result.reason = Reason::AllocationFailed;
    } catch (...) {
        result.reason = Reason::InternalError;
    }
    return result;
}

const char* volumeQualificationReasonName(VolumeQualificationReason reason) noexcept {
    constexpr std::array names{"none", "no_volume", "unsupported_combination",
        "invalid_connectivity", "invalid_topology", "uncertified_jacobian",
        "budget_exceeded", "cancelled", "allocation_failed", "internal_error"};
    const auto i = static_cast<std::size_t>(reason);
    return i < names.size() ? names[i] : names.back();
}

} // namespace paacs::mesh
