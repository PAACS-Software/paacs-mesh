// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/Tet4Jacobian.hpp"
#include "LinearJacobianIntervals.hpp"
#include "paacs/predicates/Predicates.hpp"

namespace paacs::mesh {

bool positiveTet4Jacobian(const std::array<Vec3, 4>& points) noexcept {
    // This envelope leaves ample exponent range for both the rounded
    // differences and the nonzero terms of their exact expansions, including
    // all triple products. The fallback encloses arithmetic in binary64
    // intervals even when the orientation predicate's envelope is exceeded.
    constexpr double minimum = 0x1p-200, maximum = 0x1p200;
    bool exactEnvelope = true;
    for (const auto& point : points) {
        for (const double coordinate : {point.x, point.y, point.z}) {
            const double magnitude = std::abs(coordinate);
            if (!std::isfinite(magnitude))
                return false;
            exactEnvelope &= magnitude == 0 || (magnitude >= minimum && magnitude <= maximum);
        }
    }
    if (exactEnvelope)
        return predicates::orient3d(points[0], points[1], points[2], points[3]) ==
            predicates::Sign::Positive;

    using namespace detail::linear_jacobian;
    return strictlyPositive(determinant(difference(points[1], points[0]),
                                        difference(points[2], points[0]),
                                        difference(points[3], points[0])));
}

} // namespace paacs::mesh
