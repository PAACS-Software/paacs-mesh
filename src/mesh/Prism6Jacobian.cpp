// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/Prism6Jacobian.hpp"
#include "LinearJacobianIntervals.hpp"

#include <algorithm>

namespace paacs::mesh {

Prism6JacobianCertificate certifyPrism6Jacobian(const std::array<Vec3, 6>& points) noexcept {
    using namespace detail::linear_jacobian;
    const auto baseU = difference(points[1], points[0]);
    const auto baseV = difference(points[2], points[0]);
    const auto topU = difference(points[4], points[3]);
    const auto topV = difference(points[5], points[3]);

    double minimumJacobian = infinity, volume = 0;
    // The three quadratic Bernstein coefficients on each triangle corner
    // enclose the determinant over the full reference wedge.
    for (std::size_t corner = 0; corner < 3; ++corner) {
        const auto layer = difference(points[corner + 3], points[corner]);
        const std::array coefficients{
            determinant(baseU, baseV, layer),
            times(plus(determinant(baseU, topV, layer), determinant(topU, baseV, layer)), {.5, .5}),
            determinant(topU, topV, layer)};
        for (const auto coefficient : coefficients) {
            if (!strictlyPositive(coefficient))
                return {};
            minimumJacobian = std::min(minimumJacobian, coefficient.lower);
            volume += coefficient.lower / 36 + coefficient.upper / 36;
        }
    }
    return {true, minimumJacobian, volume};
}

} // namespace paacs::mesh
