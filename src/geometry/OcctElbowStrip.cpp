// SPDX-License-Identifier: MPL-2.0
#include "OcctElbowStrip.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <set>

namespace paacs::geo::detail {
std::optional<ElbowStrip> recognizeElbowStrip(const OcctModel &model, const GSolid &solid) {
    ElbowStrip strip;
    const auto tags = solid.boundaryFaceTags();
    if (tags.size() != 10)
        return {};
    std::map<int, unsigned> vertices, edges;
    std::vector<int> caps;
    unsigned bit = 1;
    for (int tag : tags) {
        const auto wires = model.boundaryUses(tag);
        if (wires.size() != 1)
            return {};
        const auto kind = model.face(tag)->kind();
        if (wires[0].edges.size() == 8 && kind == SurfaceKind::Plane)
            caps.push_back(tag);
        else if (wires[0].edges.size() != 4 ||
                 (kind != SurfaceKind::Plane && kind != SurfaceKind::Cylinder))
            return {};
        strip.faceBits[tag] = bit;
        strip.entities[bit] = {2, tag};
        for (const auto &use : wires[0].edges) {
            if (use.degenerated || use.seam)
                return {};
            vertices[use.startVertexTag] |= bit;
            vertices[use.endVertexTag] |= bit;
            edges[use.edgeTag] |= bit;
        }
        bit <<= 1;
    }
    if (caps.size() != 2 || vertices.size() != 16 || edges.size() != 24)
        return {};
    strip.entities[0] = {3, solid.tag()};
    for (const auto &[tag, mask] : vertices)
        if (!strip.entities.emplace(mask, mesh::Classification{0, tag}).second)
            return {};
    for (const auto &[tag, mask] : edges)
        if (!strip.entities.emplace(mask, mesh::Classification{1, tag}).second)
            return {};
    strip.base = caps[0];
    strip.top = caps[1];
    const auto &ring = model.boundaryUses(strip.base)[0].edges;
    std::array<int, 8> faces{};
    int bend = -1, circles = 0;
    const auto normal = model.surfaceDescriptor(strip.base)->axis;
    if (normal.cross(model.surfaceDescriptor(strip.top)->axis).norm() > 1e-9)
        return {};
    for (int i = 0; i < 8; ++i) {
        const auto &bottom = ring[i];
        if (bottom.endVertexTag != ring[(i + 1) % 8].startVertexTag)
            return {};
        for (const int tag : model.edgeFaces(bottom.edgeTag))
            if (tag != strip.base)
                faces[i] = tag;
        if (!faces[i] || faces[i] == strip.top)
            return {};
        const auto kind = model.edge(bottom.edgeTag)->kind();
        if (kind == CurveKind::Circle) {
            ++circles;
            if (bend == -1)
                bend = i;
            if (model.face(faces[i])->kind() != SurfaceKind::Cylinder)
                return {};
        } else if (kind != CurveKind::Line || model.face(faces[i])->kind() != SurfaceKind::Plane)
            return {};
        // Each side is the translation of its bottom edge. Match a vertical
        // generator at this corner and independently sample its upper edge.
        const auto &side = model.boundaryUses(faces[i])[0].edges;
        Vec3 rise{};
        int opposite = 0;
        for (const auto &s : side) {
            if (s.edgeTag == bottom.edgeTag)
                continue;
            const auto *edge = model.edge(s.edgeTag);
            if (edges.at(s.edgeTag) & strip.faceBits.at(strip.top))
                opposite = s.edgeTag;
            else {
                if (edge->kind() != CurveKind::Line)
                    return {};
                int other = s.startVertexTag == bottom.startVertexTag ? s.endVertexTag
                            : s.endVertexTag == bottom.startVertexTag ? s.startVertexTag
                                                                      : 0;
                if (other)
                    rise = model.vertex(other)->position() -
                           model.vertex(bottom.startVertexTag)->position();
            }
        }
        if (!opposite || !(rise.norm() > 0) || rise.normalized().cross(normal).norm() > 1e-9)
            return {};
        if (!i)
            strip.rise = rise;
        const double tol = std::max(8 * model.tolerance(2, faces[i]), 1e-10 * rise.norm());
        if ((rise - strip.rise).norm() > tol)
            return {};
        auto *a = model.edge(bottom.edgeTag);
        auto *b = model.edge(opposite);
        if (a->kind() != b->kind())
            return {};
        double a0, a1, b0, b1;
        a->parameterBounds(a0, a1);
        b->parameterBounds(b0, b1);
        if ((a->pointAt(a0) + rise - b->pointAt(b0)).norm() > tol)
            std::swap(b0, b1);
        for (double u : {0., .5, 1.})
            if ((a->pointAt(a0 + u * (a1 - a0)) + rise - b->pointAt(b0 + u * (b1 - b0))).norm() >
                tol)
                return {};
    }
    if (circles != 2 || std::set<int>(faces.begin(), faces.end()).size() != 8 ||
        model.edge(ring[(bend + 4) % 8].edgeTag)->kind() != CurveKind::Circle)
        return {};
    auto directed = [&](int index, bool reverse) {
        const auto &use = ring[index];
        const auto *edge = model.edge(use.edgeTag);
        double a, b;
        edge->parameterBounds(a, b);
        const auto start =
            model.vertex(reverse ? use.endVertexTag : use.startVertexTag)->position();
        if ((edge->pointAt(b) - start).norm2() < (edge->pointAt(a) - start).norm2())
            std::swap(a, b);
        return StripEdge{edge, a, b, faces[index]};
    };
    for (int j = 0; j < 3; ++j) {
        strip.side[0][j] = directed((bend + 7 + j) % 8, false);
        strip.side[1][j] = directed((bend + 5 - j) % 8, true);
    }
    strip.inlet = faces[(bend + 6) % 8];
    strip.outlet = faces[(bend + 2) % 8];
    const auto *c0 = model.surfaceDescriptor(strip.side[0][1].face);
    const auto *c1 = model.surfaceDescriptor(strip.side[1][1].face);
    strip.radius = std::max(c0->radius, c1->radius);
    strip.gap = std::abs(c0->radius - c1->radius);
    const double tol =
        std::max(1e-10 * strip.radius, 8 * model.tolerance(2, strip.side[0][1].face));
    if (!(strip.gap > tol && std::min(c0->radius, c1->radius) > tol) ||
        c0->axis.cross(normal).norm() > 1e-9 || c1->axis.cross(normal).norm() > 1e-9 ||
        (c0->origin - c1->origin).cross(normal).norm() > tol)
        return {};
    strip.angle = strip.side[0][1].edge->length() / c0->radius;
    if (!(strip.angle > 0 && strip.angle <= std::numbers::pi + 1e-9) ||
        std::abs(strip.angle - strip.side[1][1].edge->length() / c1->radius) > 1e-9)
        return {};
    for (int j = 0; j < 3; ++j) {
        const auto &a = strip.side[0][j];
        const auto &b = strip.side[1][j];
        for (double t : {0., .5, 1.}) {
            const Vec3 across = b.point(t) - a.point(t);
            if (std::abs(across.norm() - strip.gap) > tol || std::abs(across.dot(normal)) > tol ||
                std::abs(across.dot(a.tangent(t))) > tol ||
                (a.tangent(t) - b.tangent(t)).norm() > 1e-8)
                return {};
        }
        if (j && ((a.tangent(0) - strip.side[0][j - 1].tangent(1)).norm() > 1e-8 ||
                  (b.tangent(0) - strip.side[1][j - 1].tangent(1)).norm() > 1e-8))
            return {};
    }
    return strip;
}
} // namespace paacs::geo::detail
