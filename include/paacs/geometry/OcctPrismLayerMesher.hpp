// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/algo/MixedMeshQuality.hpp"
#include "paacs/geometry/OcctModel.hpp"
#include "paacs/mesh/LinearVolumeAudit.hpp"

namespace paacs::geo {

struct OcctPrismLayerOptions {
    std::vector<int> wallFaceTags;
    double targetSize = 0.2;
    double firstLayerThickness = 0.025;
    double growthRatio = 1.2;
    std::uint32_t layers = 4;
    // On a concentric annulus or a supported duct, keep the longest common prefix that leaves a
    // positive core. The first height and growth are unchanged.
    bool fitLayersToGap = false;
    double maximumChordError = 0;
    double maximumRelativeVolumeError = 0.01;
    std::uint64_t maximumNodes = 5'000'000, maximumCells = 5'000'000;
    std::uint64_t maximumOutputBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumWorkingBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumWork = 50'000'000, maximumValidationWork = 50'000'000;
    mesh::LinearVolumeAuditLimits auditLimits{};
    int threads = 1;
    const std::atomic<bool>* cancellation = nullptr;
    double minimumCoreThickness = 0; // mm along the wall-to-wall columns, or radial clearance
};

enum class OcctPrismLayerReason : std::uint8_t {
    None, InvalidRequest, UnsupportedBody, UnsupportedWallFace, LayersConsumeCore,
    BudgetExceeded, Cancelled, CoreMeshingFailed, InvalidLayerGeometry, BoundaryAuditFailed,
    GeometryTolerance, AllocationFailed, InternalError
};

struct OcctPrismLayerPatchReport {
    int faceTag = -1;
    std::uint32_t layers = 0;
    double minimumFirstLayerThickness = 0, maximumFirstLayerThickness = 0;
    double minimumGrowth = 1, maximumGrowth = 1;
    double minimumTotalThickness = 0, maximumTotalThickness = 0;
};

struct OcctPrismLayerOutcome {
    bool published = false, destinationUnchanged = true;
    bool exteriorEmbedded = false;
    bool layersReduced = false;
    std::uint32_t requestedLayers = 0;
    OcctPrismLayerReason reason = OcctPrismLayerReason::InternalError;
    mesh::LinearVolumeAudit audit{};
    algo::MixedMeshQualityReport quality{};
    std::uint64_t tet4 = 0, prism6 = 0, interfaceTriangles = 0;
    double minimumPrismJacobianBound = 0;
    double cadVolume = 0, meshVolume = 0, relativeVolumeError = 0, chordErrorBound = 0;
    std::vector<OcctPrismLayerPatchReport> patches;
    // Actual surfaces bounding the shortest column of a supported duct.
    std::array<int, 2> gapFaces{-1,-1};
    double minimumColumnGap = 0;
    double requestedCoreThickness = 0, achievedCoreThickness = 0;
};

// Single verified CAD cylinder, concentric annulus, solid circular elbow, or
// six-faced planar duct with straight parallel columns, or an extruded constant-width
// rectangular elbow with tangent straight leads.
// Each selected wall gets the same inward schedule. The Tet4 core and
// wall stacks share triangle IDs. Refusals leave the destination intact.
OcctPrismLayerOutcome meshOcctPrismLayers(const OcctModel&, const OcctPrismLayerOptions&,
                                         mesh::Mesh& destination) noexcept;
const char* occtPrismLayerReasonName(OcctPrismLayerReason) noexcept;

} // namespace paacs::geo
