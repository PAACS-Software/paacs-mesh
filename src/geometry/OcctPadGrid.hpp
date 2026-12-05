// PAACS Mesh
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "paacs/geometry/OcctMesher.hpp"

namespace paacs::geo::detail {
struct OcctPadContact;

struct OcctPadGridOutcome {
    NativeCadMeshReason reason = NativeCadMeshReason::InternalError;
    std::uint64_t workUsed = 0;
    std::array<mesh::Mesh, 2> bodies;
};

// Mesh the two certified rectangular prisms with one plane subdivision.
// Each result still owns its own nodes, including both copies of the contact.
OcctPadGridOutcome meshOcctPadGrid(const OcctPadContact&, const NativeCadMeshOptions&,
                                   std::uint64_t remainingWork) noexcept;
} // namespace paacs::geo::detail
