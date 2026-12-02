// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/mesh/LinearVolumeAudit.hpp"

#include <array>
#include <optional>

namespace paacs::algo {

enum class Hex27Reason : std::uint8_t {
    None,
    InvalidSource,
    UncertifiedJacobian,
    BudgetExceeded,
    Cancelled,
    AllocationFailed,
    InternalError
};

// Analytic map for an already verified uniformly spaced annular Hex8 sweep.
// The caller must establish the original CAD identity and own the fidelity
// tolerances. Its linear corner nodes remain fixed.
struct Hex27AnnularMap {
    Vec3 origin{}, axis{0, 0, 1};
    double innerRadius = 0, outerRadius = 0, height = 0;
    std::uint32_t angularSegments = 0;
    double maximumCadError = 0;
};

struct Hex27Limits {
    std::uint64_t maximumNodes = 1'000'000;
    std::uint64_t maximumCells = 5'000'000;
    std::uint64_t maximumOutputBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumWorkingBytes = 512ULL * 1024 * 1024;
    std::uint64_t maximumCertificateBoxes = 50'000'000;
    mesh::LinearVolumeAuditLimits audit{};
    std::optional<Hex27AnnularMap> annulus;
};

struct Hex27Outcome {
    bool published = false;
    Hex27Reason reason = Hex27Reason::InternalError;
    std::uint64_t certifiedCells = 0;
    std::uint64_t boundaryQuad9 = 0;
    std::uint64_t certificateBoxes = 0;
    std::uint64_t outputBytes = 0;
    double volume = 0, maximumCadErrorEstimate = 0, maximumCadSampleError = 0;
};

// Bounding boxes of the derivative's Bernstein coefficients enclose the
// determinant over the entire reference cube. Failure includes unresolved
// cases. Points use VTK Hex27 order, as does CellType::Hex27.
bool positiveHex27Jacobian(const std::array<Vec3, 27> &points) noexcept;

// Elevate a conforming Hex8 mesh with an explicit Quad4 exterior. Line2
// feature edges, when present, become Line3. The additional nodes interpolate
// the source geometry. Corner nodes and every cell classification are retained.
// Each emitted element is certified after rounding and before publication.
Hex27Outcome elevateHex27(const mesh::Mesh &source, const Hex27Limits &limits,
                          mesh::Mesh &destination) noexcept;

const char *hex27ReasonName(Hex27Reason reason) noexcept;

} // namespace paacs::algo
