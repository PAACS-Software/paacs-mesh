// PAACS Mesh
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "paacs/geometry/OcctMesher.hpp"
#include <span>
#include <vector>

namespace paacs::geo::detail {
struct OcctBoxFrame;
struct OcctBoxFaceContactOutcome;
struct OcctPadRectangle;

struct OcctPadGridOutcome {
    NativeCadMeshReason reason = NativeCadMeshReason::InternalError;
    std::uint64_t workUsed = 0;
    std::vector<mesh::Mesh> bodies; // same order as the input rectangles
};

// Use one plane subdivision for the plate and its one or two pads. Each mesh
// owns its nodes until the caller validates and joins the certified face pairs.
OcctPadGridOutcome meshOcctPadGrid(const OcctBoxFrame&, std::span<const OcctPadRectangle>,
    std::span<const OcctBoxFaceContactOutcome>, const NativeCadMeshOptions&, std::uint64_t remainingWork) noexcept;
} // namespace paacs::geo::detail
