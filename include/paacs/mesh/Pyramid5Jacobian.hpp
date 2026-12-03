// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/core/Types.hpp"
#include <array>

namespace paacs::mesh {

// Certify positivity in the complete canonical Pyramid5 collapsed map, with
// the expected parameter singularity at the apex. Certified determinant
// signs at the four base corners bound the remaining factor. Failure can
// include an unresolved positive cell.
bool positivePyramid5Jacobian(const std::array<Vec3, 5>& points) noexcept;

} // namespace paacs::mesh
