// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/core/Types.hpp"
#include <array>

namespace paacs::mesh {

// Positivity certificate for the complete affine Tet4 map. Uses the exact
// orientation predicate within a conservative arithmetic envelope and a
// positive outward interval determinant for wider coordinate ranges.
// Failure can include a numerically unresolved positive cell.
bool positiveTet4Jacobian(const std::array<Vec3, 4>& points) noexcept;

} // namespace paacs::mesh
