// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/Pyramid5Jacobian.hpp"
#include "paacs/mesh/Tet4Jacobian.hpp"

namespace paacs::mesh {

bool positivePyramid5Jacobian(const std::array<Vec3, 5>& points) noexcept {
    // For the bilinear base B(u,v) and apex A, the canonical map is
    // X=(1-w)B+wA. Its determinant factors as (1-w)^2 det(Bu,Bv,A-B).
    // The second factor is bilinear in (u,v), so four positive corner
    // determinants prove positivity throughout the base parameter square.
    const auto& apex = points[4];
    for (std::size_t corner = 0; corner < 4; ++corner) {
        if (!positiveTet4Jacobian({points[corner], points[(corner + 1) % 4],
                                   points[(corner + 3) % 4], apex}))
            return false;
    }
    return true;
}

} // namespace paacs::mesh
