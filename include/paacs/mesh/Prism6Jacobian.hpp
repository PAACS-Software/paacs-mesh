// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/core/Types.hpp"
#include <array>

namespace paacs::mesh {

struct Prism6JacobianCertificate {
    bool certified = false;
    double minimumJacobian = 0;
    double volume = 0;
};

// Sufficient positivity certificate for the complete isoparametric wedge in
// canonical Prism6 order. The determinant is affine on each cross-section
// triangle and quadratic through the layer. Its outward-rounded Bernstein
// coefficient intervals also give a lower bound and an integrated volume
// estimate when certified. Failure can include an unresolved positive cell.
Prism6JacobianCertificate certifyPrism6Jacobian(const std::array<Vec3, 6>& points) noexcept;

} // namespace paacs::mesh
