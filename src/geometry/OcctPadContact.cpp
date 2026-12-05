// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "OcctPadContact.hpp"
#include "OcctBoxContactInternal.hpp"
#include "OcctModelInternal.hpp"
#include "paacs/predicates/Predicates.hpp"
#include "paacs/topo/ElementTraits.hpp"
#include <Standard_OutOfMemory.hxx>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace paacs::geo::detail {
namespace {
using namespace boxContact;
using Interval = std::array<double, 2>;

// Independently certified right-handed box frames must have one common
// extrusion direction. Three common directions belong to the mapped box path.
std::array<int, 2> commonAxis(const std::array<OcctBoxGridSource, 2>& boxes) {
    std::array<int, 2> found{-1, -1};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (boxes[0].frame.axes[i].cross(boxes[1].frame.axes[j]).norm() > 2e-12) continue;
            need(found[0] == -1, Reason::UnsupportedBody);
            found = {i, j};
        }
    }
    need(found[0] >= 0, Reason::UnsupportedBody);
    return found;
}

int hexCorner(const std::array<bool, 3>& high) {
    return (high[2] ? 4 : 0) + (high[1] ? (high[0] ? 2 : 3) : (high[0] ? 1 : 0));
}

int edgeTag(const OcctBoxGridSource& box, int a, int b) {
    const auto& hex = topo::traits(topo::ElementType::Hex8);
    for (unsigned i = 0; i < hex.edgeCount; ++i) {
        const auto edge = hex.edges[i];
        if ((a == edge.a && b == edge.b) || (a == edge.b && b == edge.a)) return box.block.edgeClassifications[i].tag;
    }
    throw Stop{Reason::UnsupportedBody};
}

int faceTag(const OcctBoxGridSource& box, int axis, bool high) {
    constexpr int faces[3][2]{{5, 3}, {2, 4}, {0, 1}}; // structured -X/+X, -Y/+Y, -Z/+Z
    return box.block.boundaryClassifications[faces[axis][high]].tag;
}

OcctPadRectangle rectangle(const OcctModel& model, const OcctBoxGridSource& box, const OcctBoxFrame& frame,
                           int normal, std::array<Interval, 2>& heights, double& scale, Context& context) {
    OcctPadRectangle rect;
    rect.bodyTag = box.block.volumeClassification.tag;
    int u = (normal+1)%3, v = (normal+2)%3;
    const bool backwards = box.frame.axes[normal].dot(frame.axes[2]) < 0;
    if (backwards) std::swap(u, v);
    const double inf = std::numeric_limits<double>::infinity();
    std::array<std::array<int, 4>, 2> corners;
    for (int cap = 0; cap < 2; ++cap) {
        const bool high = static_cast<bool>(cap) != backwards;
        rect.capFaces[cap] = faceTag(box, normal, high);
        auto& bounds = heights[cap];
        bounds = {inf, -inf};
        for (int i = 0; i < 4; ++i) {
            context.tick();
            std::array<bool, 3> mask{};
            mask[u] = (i == 1 || i == 2);
            mask[v] = (i == 2 || i == 3);
            mask[normal] = high;
            const int corner = corners[cap][i] = hexCorner(mask);
            const int tag = rect.vertices[cap][i] = box.block.vertexClassifications[corner].tag;
            // Use the original CAD corner interval for coplanarity, independently
            // of the ideal oriented box that passed the native volume check.
            const auto p = frame.toLocal(model.vertex(tag)->position());
            bounds[0] = std::min(bounds[0], p.z);
            bounds[1] = std::max(bounds[1], p.z);
            scale = std::max({scale, std::abs(p.x), std::abs(p.y), std::abs(p.z)});
            if (cap == 0) {
                const Vec3 local{mask[0] ? box.upper.x : box.lower.x, mask[1] ? box.upper.y : box.lower.y,
                                 mask[2] ? box.upper.z : box.lower.z};
                const auto xy = frame.toLocal(box.frame.toWorld(local));
                rect.corners[i] = {xy.x, xy.y};
            }
        }
        rect.z[cap] = std::midpoint(bounds[0], bounds[1]);
        for (int i = 0; i < 4; ++i) rect.capEdges[cap][i] = edgeTag(box, corners[cap][i], corners[cap][(i+1)%4]);
    }
    for (int i = 0; i < 4; ++i) rect.uprightEdges[i] = edgeTag(box, corners[0][i], corners[1][i]);
    rect.sideFaces = {faceTag(box, v, false), faceTag(box, u, true), faceTag(box, v, true), faceTag(box, u, false)};
    need(heights[0][1] < heights[1][0], Reason::UnsupportedBody);
    return rect;
}

double cross(Vec2 a, Vec2 b) { return a.u*b.v - a.v*b.u; }
template<class Points> double polygonArea(const Points& points) {
    double twiceArea = 0;
    for (std::size_t i = 2; i < points.size(); ++i)
        twiceArea += cross(points[i-1] - points[0], points[i] - points[0]);
    return 0.5 * twiceArea;
}

// Clip four CCW half-planes. Exact side tests include an on-line input
// vertex once. Interpolate only a strict crossing to avoid doubled vertices.
std::vector<Vec2> clip(const OcctPadRectangle& first, const OcctPadRectangle& second, Context& context) {
    using predicates::Sign;
    std::vector<Vec2> polygon(first.corners.begin(), first.corners.end());
    for (int edge = 0; edge < 4 && !polygon.empty(); ++edge) {
        const auto a = second.corners[edge], b = second.corners[(edge+1)%4];
        std::vector<Vec2> output;
        auto prev = polygon.back();
        auto side = predicates::orient2d(a, b, prev);
        for (const auto p : polygon) {
            context.tick();
            const auto next = predicates::orient2d(a, b, p);
            if ((side == Sign::Negative && next == Sign::Positive) || (side == Sign::Positive && next == Sign::Negative)) {
                const auto d = b - a;
                const double atPrev = cross(d, prev-a), atP = cross(d, p-a);
                const double t = atPrev / (atPrev - atP);
                need(std::isfinite(t) && t >= 0 && t <= 1, Reason::GeometryError);
                output.push_back(prev + (p - prev)*t);
            }
            if (next != Sign::Negative) output.push_back(p);
            prev = p;
            side = next;
        }
        polygon.swap(output);
    }
    return polygon;
}

struct CapDirection {
    Vec3 normal;
    double angularUncertainty;
};
CapDirection capDirection(const OcctModel& model, const OcctPadRectangle& box, int cap) {
    const auto normal = model.surfaceDescriptor(box.capFaces[cap])->axis.normalized();
    const auto& tags = box.vertices[cap];
    const auto origin = model.vertex(tags[0])->position();
    double shortestEdge = std::numeric_limits<double>::infinity(), residual = 0;
    for (int i = 0; i < 4; ++i) {
        const auto p = model.vertex(tags[i])->position();
        shortestEdge = std::min(shortestEdge, (p - model.vertex(tags[(i+1)%4])->position()).norm());
        residual = std::max(residual, std::abs((p-origin).dot(normal)));
    }
    need(shortestEdge > 0 && std::isfinite(shortestEdge), Reason::UnsupportedBody);
    return {normal, 4*residual/shortestEdge};
}

void certify(const OcctModel& model, OcctPadContact& pad, Context& context) {
    auto& contact = pad.contact;
    const std::array<OcctBoxGridSource, 2> boxes{certifyIndependentBox(model, contact.firstBodyTag, context),
                                                 certifyIndependentBox(model, contact.secondBodyTag, context)};
    const auto normals = commonAxis(boxes);
    auto& frame = pad.frame;
    frame.identity = false;
    frame.origin = model.vertex(boxes[0].block.vertexClassifications[0].tag)->position();
    frame.axes[2] = boxes[0].frame.axes[normals[0]];
    frame.axes[0] = boxes[0].frame.axes[(normals[0]+1)%3];
    frame.axes[1] = frame.axes[2].cross(frame.axes[0]).normalized();
    std::array<std::array<Interval, 2>, 2> heights;
    double scale = 0;
    for (int i = 0; i < 2; ++i) pad.bodies[i] = rectangle(model, boxes[i], frame, normals[i], heights[i], scale, context);
    const auto n = frame.axes[2];
    // Subtraction of nearby values along an exact world axis preserves the
    // imported levels. An oblique dot product has a small arithmetic allowance.
    const bool cartesian = (n.x == 0) + (n.y == 0) + (n.z == 0) == 2;
    const double arithmetic = cartesian ? 0. : 32 * std::numeric_limits<double>::epsilon() * scale;
    frame.roundoff = 32 * std::numeric_limits<double>::epsilon() * scale;
    for (const auto& body : heights) for (const auto& cap : body)
        frame.roundoff = std::max(frame.roundoff, arithmetic + 4*(cap[1]-cap[0]));
    need(frame.roundoff <= 1e-10, Reason::UnsupportedBody);
    pad.overlap = clip(pad.bodies[0], pad.bodies[1], context);
    const double area2d = polygonArea(pad.overlap);
    need(std::isfinite(area2d) && area2d > 0, Reason::PartialFaceContact);
    const int lower = pad.bodies[0].z[0] <= pad.bodies[1].z[0] ? 0 : 1;
    const int upper = 1-lower;
    // An almost-parallel cap can cross the plane; overlapping projected
    // height intervals alone then falsely resemble a bonded face. Compare
    // the original surface normals with a bound from each cap's own stored
    // corner/plane precision, independent of the chosen reference box.
    const auto capA = capDirection(model, pad.bodies[lower], 1), capB = capDirection(model, pad.bodies[upper], 0);
    const double angularResolution = 8 * std::numeric_limits<double>::epsilon() +
                                     capA.angularUncertainty + capB.angularUncertainty;
    need(capA.normal.cross(capB.normal).norm() <= std::min(2e-12, angularResolution), Reason::UnsupportedBody);
    const auto& top = heights[lower][1];
    const auto& bottom = heights[upper][0];
    auto& measurements = contact.measurements.emplace();
    measurements.bodyTags = {contact.firstBodyTag, contact.secondBodyTag};
    if (bottom[0]-arithmetic > top[1]+arithmetic) {
        measurements.relation = "gap";
        measurements.gap = pad.bodies[upper].z[0] - pad.bodies[lower].z[1];
        throw Stop{Reason::PartialFaceContact};
    }
    if (top[0]-arithmetic > bottom[1]+arithmetic) {
        measurements.relation = "material_overlap";
        const double depth = std::min(pad.bodies[upper].z[1], pad.bodies[lower].z[1]) - pad.bodies[upper].z[0];
        measurements.overlapVolume = area2d * depth;
        throw Stop{Reason::MaterialOverlap};
    }
    const double z = std::midpoint(std::max(top[0], bottom[0])-arithmetic, std::min(top[1], bottom[1])+arithmetic);
    pad.bodies[lower].z[1] = pad.bodies[upper].z[0] = z;
    auto& patch = contact.footprint;
    patch.frame = frame;
    patch.area = area2d;
    patch.normalAxis = 2;
    patch.lower = patch.upper = {pad.overlap[0].u, pad.overlap[0].v, z};
    for (const auto p : pad.overlap) {
        patch.lower.x = std::min(patch.lower.x, p.u);
        patch.lower.y = std::min(patch.lower.y, p.v);
        patch.upper.x = std::max(patch.upper.x, p.u);
        patch.upper.y = std::max(patch.upper.y, p.v);
    }
    for (int i = 0; i < 2; ++i) {
        patch.faceTags[i] = pad.bodies[i].capFaces[i == lower ? 1 : 0];
        const auto& other = pad.bodies[1-i].corners;
        for (auto p : pad.bodies[i].corners)
            for (int j = 0; j < 4; ++j)
                if (predicates::orient2d(other[j], other[(j+1)%4], p) == predicates::Sign::Negative) patch.wholeFaces[i] = false;
    }
    const auto material = common(OcctModelAccess::solid(model, contact.firstBodyTag),
                                 OcctModelAccess::solid(model, contact.secondBodyTag), context);
    need(!has(material, TopAbs_SOLID), Reason::MaterialOverlap);
    const auto nativePatch = common(OcctModelAccess::face(model, patch.faceTags[0]),
                                    OcctModelAccess::face(model, patch.faceTags[1]), context);
    need(has(nativePatch, TopAbs_FACE), Reason::PartialFaceContact);
    contact.nativeSkinArea = area(nativePatch);
    need(std::isfinite(contact.nativeSkinArea) && std::abs(contact.nativeSkinArea - area2d) <= 1e-10 * area2d,
         Reason::GeometryError);
    measurements.relation = "face_contact";
}
} // namespace

OcctPadContact admitOcctPadContact(const OcctModel& model, int firstBodyTag, int secondBodyTag,
                                   const OcctBoxContactOptions& options) noexcept {
    using namespace boxContact;
    OcctPadContact result;
    auto& contact = result.contact;
    contact.firstBodyTag = firstBodyTag;
    contact.secondBodyTag = secondBodyTag;
    Context context{options, contact.workUsed};
    std::string before;
    try {
        validate(options, context);
        need(firstBodyTag != secondBodyTag && model.solids().size() == 2, Reason::InvalidRequest);
        context.tick();
        before = snapshot(model, options.maximumSnapshotBytes);
        certify(model, result, context);
        context.tick();
        contact.sourceImmutabilityVerified = unchanged(model, before, options);
        need(contact.sourceImmutabilityVerified, Reason::SourceChanged);
        contact.reason = Reason::None;
        contact.admitted = true;
    } catch (const Stop& stopped) { contact.reason = stopped.reason; }
    catch (const Standard_OutOfMemory&) { contact.reason = Reason::AllocationFailed; }
    catch (const std::bad_alloc&) { contact.reason = Reason::AllocationFailed; }
    catch (...) { contact.reason = Reason::InternalError; }
    if (!contact.admitted && !before.empty()) {
        contact.sourceImmutabilityVerified = unchanged(model, before, options);
        if (!contact.sourceImmutabilityVerified) contact.reason = Reason::SourceChanged;
    }
    return result;
}
} // namespace paacs::geo::detail
