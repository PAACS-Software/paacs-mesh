// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/core/Types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace paacs::mesh::detail::linear_jacobian {

static_assert(std::numeric_limits<double>::is_iec559);
inline constexpr double infinity = std::numeric_limits<double>::infinity();
struct Interval { double lower, upper; };
using IntervalVec = std::array<Interval, 3>;

inline Interval plus(Interval a, Interval b) noexcept {
    return {std::nextafter(a.lower + b.lower, -infinity),
            std::nextafter(a.upper + b.upper, infinity)};
}

inline Interval minus(Interval a, Interval b) noexcept {
    return plus(a, {-b.upper, -b.lower});
}

inline Interval times(Interval a, Interval b) noexcept {
    const std::array products{a.lower * b.lower, a.lower * b.upper,
                              a.upper * b.lower, a.upper * b.upper};
    if (!std::all_of(products.begin(), products.end(), [](double value) { return std::isfinite(value); }))
        return {-infinity, infinity};
    const auto [lo, hi] = std::minmax_element(products.begin(), products.end());
    return {std::nextafter(*lo, -infinity), std::nextafter(*hi, infinity)};
}

inline IntervalVec difference(Vec3 a, Vec3 b) noexcept {
    return {minus({a.x, a.x}, {b.x, b.x}), minus({a.y, a.y}, {b.y, b.y}),
            minus({a.z, a.z}, {b.z, b.z})};
}

inline Interval determinant(const IntervalVec& a, const IntervalVec& b, const IntervalVec& c) noexcept {
    return plus(minus(times(a[0], minus(times(b[1], c[2]), times(b[2], c[1]))),
                      times(a[1], minus(times(b[0], c[2]), times(b[2], c[0])))),
                times(a[2], minus(times(b[0], c[1]), times(b[1], c[0]))));
}

inline bool strictlyPositive(Interval value) noexcept {
    return value.lower > 0 && std::isfinite(value.upper);
}

} // namespace paacs::mesh::detail::linear_jacobian
