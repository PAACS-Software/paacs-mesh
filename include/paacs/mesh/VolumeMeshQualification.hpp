// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "paacs/mesh/Mesh.hpp"
#include "paacs/mesh/LinearVolumeAudit.hpp"
#include <atomic>
#include <cstdint>

namespace paacs::mesh {

enum class VolumeQualificationReason : std::uint8_t {
    None, NoVolume, UnsupportedCombination, InvalidConnectivity, InvalidTopology,
    UncertifiedJacobian, BudgetExceeded, Cancelled, AllocationFailed, InternalError
};

struct VolumeQualificationLimits {
    std::uint64_t maximumTemporaryBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumIncidences = 12'000'000;
    std::uint64_t maximumJacobianChecks = 5'000'000;
    bool requireBoundary = false;
    const std::atomic<bool>* cancellation = nullptr;
    bool collectBodyInterfaces = false;
};

struct VolumeQualification {
    bool complete = false;
    bool valid = false;
    bool topologyValid = false;
    bool boundaryCompared = false;
    bool shapeQualityAvailable = false;
    VolumeQualificationReason reason = VolumeQualificationReason::InternalError;
    std::uint64_t tet4 = 0, tet10 = 0, prism6 = 0, pyramid5 = 0, hex8 = 0, hex27 = 0;
    std::uint64_t boundaryCells = 0, interiorFaces = 0, exteriorFaces = 0;
    std::uint64_t missingBoundary = 0, unexpectedBoundary = 0, duplicateBoundary = 0;
    std::uint64_t nonmanifoldFaces = 0, inconsistentOrientation = 0;
    std::uint64_t nonconformingEdges = 0, nonconformingFaces = 0, nonconformingNodes = 0;
    std::uint64_t invalidConnectivity = 0, invalidClassification = 0;
    std::uint64_t nonfiniteNodes = 0, unusedNodes = 0, unsupportedCells = 0;
    std::uint64_t certifiedCells = 0, uncertifiedCells = 0;
    std::uint64_t uncertifiedTet4 = 0, uncertifiedTet10 = 0, uncertifiedHex27 = 0;
    Index firstFailingCell = kInvalidIndex;
    double minimumShapeQuality = 0;
    bool bodyInterfacesMeasured = false;
    std::vector<BodyInterfaceSummary> bodyInterfaces;
};

// Recheck the artifact's local topology and positive element maps from its
// coordinates and connectivity. When a surface is present it must cover the
// exterior. requireBoundary also enforces this for volume-only inputs.
// Shape statistics (when available) are separate from topological validity.
VolumeQualification qualifyVolumeMesh(const Mesh&, const VolumeQualificationLimits& = {}) noexcept;
const char* volumeQualificationReasonName(VolumeQualificationReason) noexcept;

} // namespace paacs::mesh
