// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "paacs/mesh/Mesh.hpp"
#include <atomic>
#include <cstdint>

namespace paacs::mesh {

struct QuadraticVolumeAuditLimits {
    std::uint64_t maximumTemporaryBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumIncidences = 12'000'000;
    std::uint64_t maximumJacobianChecks = 1'000'000;
    const std::atomic<bool>* cancellation = nullptr;
    bool requireBoundary = false;
    bool requireBoundaryWinding = false;
};

struct QuadraticVolumeAudit {
    bool complete = false, valid = false;
    bool budgetExceeded = false, cancelled = false, allocationFailed = false;
    std::uint64_t temporaryBytes = 0;
    std::uint64_t tet10 = 0, hex27 = 0, boundaryCells = 0, certifiedCells = 0;
    std::uint64_t interiorFaces = 0, exteriorFaces = 0, missingBoundary = 0;
    std::uint64_t unexpectedBoundary = 0, duplicateBoundary = 0, nonmanifoldFaces = 0;
    std::uint64_t inconsistentOrientation = 0, inconsistentBoundaryOrientation = 0;
    std::uint64_t nonconformingEdges = 0, nonconformingFaces = 0, nonconformingNodes = 0;
    std::uint64_t invalidConnectivity = 0, invalidClassification = 0, nonfiniteNodes = 0;
    std::uint64_t unusedNodes = 0, unsupportedCells = 0;
    std::uint64_t uncertifiedTet10 = 0, uncertifiedHex27 = 0;
    Index firstFailingCell = kInvalidIndex;
};

// Audit the supplied quadratic cells directly. Check exact shared midsides,
// face centres, corner cycles and volume face incidence, then require a
// positive whole-element Jacobian certificate for each Tet10 and Hex27.
// Tri6 and Quad9 boundary coverage is required if present or requested.
// Explicit Line3 cells must correspond to volume edges. Optional surface
// winding assumes the input uses outward facets. The audit reads no CAD,
// does not move nodes, and does not check global intersections.
// Temporary bytes cover the node and incidence arrays. Each Jacobian check
// has a finite certificate budget. Sorting and individual element
// certification are polled before and after, not during.
QuadraticVolumeAudit auditQuadraticVolume(
    const Mesh&, const QuadraticVolumeAuditLimits& = {}) noexcept;

} // namespace paacs::mesh
