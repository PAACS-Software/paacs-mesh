// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/Prism6Jacobian.hpp"
#include "paacs/mesh/Pyramid5Jacobian.hpp"
#include "paacs/mesh/Tet4Jacobian.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {

void expect(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

void checkTet() {
    using paacs::Vec3;
    using paacs::mesh::positiveTet4Jacobian;
    std::array<Vec3, 4> nearlyFlat{{{0, 0, 0}, {1, 0, 1}, {0, 1, 1},
                                   {.5, .5, std::nextafter(1., 2.)}}};
    expect(positiveTet4Jacobian(nearlyFlat), "near-flat positive Tet4 passes exact orientation");
    nearlyFlat[3].z = std::nextafter(1., 0.);
    expect(!positiveTet4Jacobian(nearlyFlat), "near-flat inverted Tet4 is rejected");

    const double scale = 0x1p240;
    std::array<Vec3, 4> extreme{{{0, 0, 0}, {scale, 0, 0}, {0, scale, 0}, {0, 0, scale}}};
    expect(positiveTet4Jacobian(extreme), "wide finite Tet4 passes interval determinant");
    extreme[3].z = -scale;
    expect(!positiveTet4Jacobian(extreme), "wide inverted Tet4 is rejected");
    extreme[3].z = -std::numeric_limits<double>::max();
    expect(!positiveTet4Jacobian(extreme), "unresolved overflowing Tet4 is rejected");
}

void checkPrism() {
    using paacs::Vec3;
    const std::array<Vec3, 6> prism{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
                                   {0, 0, 1}, {1, 0, 1}, {0, 1, 1}}};
    const auto regular = paacs::mesh::certifyPrism6Jacobian(prism);
    expect(regular.certified && regular.minimumJacobian > .99 && regular.minimumJacobian <= 1,
           "unit prism determinant is certified");
    expect(std::abs(regular.volume - .5) < 1e-14, "exact unit prism volume");

    auto folded = prism;
    // The top triangle is a half turn from the base, so both end
    // determinants are positive and the middle cross section collapses.
    folded[4].x = -1;
    folded[5].y = -1;
    expect(!paacs::mesh::certifyPrism6Jacobian(folded).certified,
           "prism interior collapse cannot be certified");

    auto unrepresentable = prism;
    unrepresentable[1].x = std::numeric_limits<double>::infinity();
    expect(!paacs::mesh::certifyPrism6Jacobian(unrepresentable).certified,
           "prism non-finite position cannot be certified");
}

void checkPyramid() {
    using paacs::Vec3;
    const std::array<Vec3, 5> pyramid{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {.5, .5, 1}}};
    expect(paacs::mesh::positivePyramid5Jacobian(pyramid), "unit pyramid determinant is positive");

    auto warped = pyramid;
    warped[2].z = .25;
    expect(paacs::mesh::positivePyramid5Jacobian(warped), "warped bilinear pyramid base");

    auto concave = pyramid;
    // Both conventional diagonal subtets are positive for this base.
    // The bilinear base folds at the inward corner.
    concave[2] = {.2, .2, 0};
    expect(!paacs::mesh::positivePyramid5Jacobian(concave), "pyramid concave base folds map");

    auto inverted = pyramid;
    inverted[4].z = -1;
    expect(!paacs::mesh::positivePyramid5Jacobian(inverted), "pyramid inverted apex");
    inverted[4].z = std::numeric_limits<double>::quiet_NaN();
    expect(!paacs::mesh::positivePyramid5Jacobian(inverted), "pyramid non-finite apex");
}

} // namespace

int main() {
    try {
        checkTet();
        checkPrism();
        checkPyramid();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
