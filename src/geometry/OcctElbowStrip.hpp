// SPDX-License-Identifier: MPL-2.0
#pragma once
#include "paacs/geometry/OcctModel.hpp"
#include "paacs/mesh/Mesh.hpp"
#include <array>
#include <map>

namespace paacs::geo::detail {
struct StripEdge {
    const GEdge *edge = nullptr;
    double start = 0, end = 0;
    int face = 0;
    Vec3 point(double u) const { return edge->pointAt(start + u * (end - start)); }
    Vec3 tangent(double u) const {
        return edge->tangentAt(start + u * (end - start)) * (end > start ? 1. : -1.);
    }
};
struct ElbowStrip {
    std::array<StripEdge, 3> side[2];
    int base = 0, top = 0, inlet = 0, outlet = 0;
    Vec3 rise{};
    double gap = 0, angle = 0, radius = 0;
    std::map<int, unsigned> faceBits;
    std::map<unsigned, mesh::Classification> entities;
};
// Straight leads tangent to two concentric circular arcs, extruded perpendicular
// to their plane. Entity masks distinguish the CAD seams on both sides.
std::optional<ElbowStrip> recognizeElbowStrip(const OcctModel &, const GSolid &);
} // namespace paacs::geo::detail
