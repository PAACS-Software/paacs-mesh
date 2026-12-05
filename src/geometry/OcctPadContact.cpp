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
std::vector<int> commonAxis(const std::vector<OcctBoxGridSource>& boxes) {
    std::vector<int> found;
    for (int i = 0; i < 3; ++i) {
        std::vector<int> matches{i};
        for (std::size_t body = 1; body < boxes.size(); ++body) {
            const auto& axes = boxes[body].frame.axes;
            const auto match = std::find_if(axes.begin(), axes.end(), [&](Vec3 direction) {
                return boxes[0].frame.axes[i].cross(direction).norm() <= 2e-12;
            });
            if (match == axes.end()) break;
            matches.push_back(static_cast<int>(match-axes.begin()));
        }
        if (matches.size() == boxes.size()) {
            need(found.empty(), Reason::UnsupportedBody);
            found = std::move(matches);
        }
    }
    need(!found.empty(), Reason::UnsupportedBody);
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
                           int normal, std::array<Interval, 2>& heights, double& scale,
                           double& projectedCornerError, Context& context) {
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
            projectedCornerError = std::max(projectedCornerError,
                std::hypot(p.x - rect.corners[i].u, p.y - rect.corners[i].v));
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

using CapHeights = std::array<Interval, 2>;

bool separatedFootprints(const OcctPadRectangle& a, const OcctPadRectangle& b, double uncertainty) {
    // A strict separating axis proves the complete extrusions are disjoint.
    // A common projected corner or edge cannot count as pad clearance.
    const auto outside = [&](const OcctPadRectangle& polygon, const OcctPadRectangle& other) {
        for (int i = 0; i < 4; ++i) {
            const auto start = polygon.corners[i], edge = polygon.corners[(i+1)%4] - start;
            const double bound = -uncertainty * edge.norm();
            if (std::all_of(other.corners.begin(), other.corners.end(),
                [&](Vec2 p) { return cross(edge, p-start) < bound; })) return true;
        }
        return false;
    };
    return outside(a,b) || outside(b,a);
}

void certifyPatch(const OcctModel& model, OcctPadContact& pad, const CapHeights& lowerHeights,
                  const CapHeights& upperHeights, int lower, double arithmetic, Context& context) {
    auto& contact = pad.contact;
    pad.overlap = clip(pad.bodies[0], pad.bodies[1], context);
    const double area2d = polygonArea(pad.overlap);
    need(std::isfinite(area2d) && area2d > 0, Reason::PartialFaceContact);
    const int upper = 1-lower;
    // An almost-parallel cap can cross the plane; overlapping projected
    // height intervals alone then falsely resemble a bonded face. Compare
    // the original surface normals with a bound from each cap's own stored
    // corner/plane precision, independent of the chosen reference box.
    const auto capA = capDirection(model, pad.bodies[lower], 1), capB = capDirection(model, pad.bodies[upper], 0);
    const double angularResolution = 8 * std::numeric_limits<double>::epsilon() +
                                     capA.angularUncertainty + capB.angularUncertainty;
    need(capA.normal.cross(capB.normal).norm() <= std::min(2e-12, angularResolution), Reason::UnsupportedBody);
    const auto& top = lowerHeights[1];
    const auto& bottom = upperHeights[0];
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
    auto& patch = contact.footprint;
    patch.frame = pad.frame;
    patch.area = area2d;
    patch.normalAxis = 2;
    patch.lower = patch.upper = {pad.overlap[0].u, pad.overlap[0].v, 0};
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

void certify(const OcctModel& model, const std::vector<int>& tags, OcctPadAssembly& assembly, Context& context) {
    std::vector<OcctBoxGridSource> boxes;
    for (int tag : tags) boxes.push_back(certifyIndependentBox(model, tag, context));
    const auto normals = commonAxis(boxes);
    auto& frame = assembly.frame;
    frame.identity = false;
    frame.origin = model.vertex(boxes[0].block.vertexClassifications[0].tag)->position();
    frame.axes[2] = boxes[0].frame.axes[normals[0]];
    frame.axes[0] = boxes[0].frame.axes[(normals[0]+1)%3];
    frame.axes[1] = frame.axes[2].cross(frame.axes[0]).normalized();
    std::vector<CapHeights> heights(tags.size());
    double scale = 0, projectedCornerError = 0;
    for (std::size_t i = 0; i < tags.size(); ++i)
        assembly.bodies.push_back(rectangle(model, boxes[i], frame, normals[i], heights[i], scale,
                                            projectedCornerError, context));
    const auto n = frame.axes[2];
    // Original world-axis levels can be compared without a dot-product tolerance.
    const bool cartesian = (n.x == 0) + (n.y == 0) + (n.z == 0) == 2;
    frame.roundoff = 32 * std::numeric_limits<double>::epsilon() * scale;
    const double arithmetic = cartesian ? 0. : frame.roundoff;
    for (const auto& body : heights) for (const auto& cap : body)
        frame.roundoff = std::max(frame.roundoff, arithmetic + 4*(cap[1]-cap[0]));
    need(frame.roundoff <= 1e-10, Reason::UnsupportedBody);
    // Bound both original solids' excursions from the ideal projected loops
    // before using a separating axis to skip the native contact checks.
    const double separationUncertainty = frame.roundoff + 2 * projectedCornerError;

    std::vector<int> caps(tags.size(), -1);
    for (std::size_t j = 1; j < tags.size(); ++j) {
        for (std::size_t i = 0; i < j; ++i) {
            context.tick();
            const auto& a = assembly.bodies[i];
            const auto& b = assembly.bodies[j];
            if (tags.size() > 2 && separatedFootprints(a, b, separationUncertainty)) continue;
            auto& pad = assembly.contacts.emplace_back();
            pad.contact.firstBodyTag = tags[i];
            pad.contact.secondBodyTag = tags[j];
            pad.frame = frame;
            pad.bodies = {a, b};
            const bool aLower = a.z[0] <= b.z[0];
            certifyPatch(model, pad, heights[aLower ? i : j], heights[aLower ? j : i], aLower ? 0 : 1,
                         arithmetic, context);
            const int ac = aLower ? 1 : 0, bc = 1-ac;
            // A plate can participate twice, but through the same original face.
            need((caps[i] < 0 || caps[i] == ac) && (caps[j] < 0 || caps[j] == bc), Reason::UnsupportedBody);
            caps[i] = ac;
            caps[j] = bc;
        }
    }
    need(assembly.contacts.size() == tags.size()-1, Reason::PartialFaceContact);
    // Pairwise plane coincidences do not guarantee all three have a common
    // representable plane. Intersect all original mating-cap intervals.
    double lo = -std::numeric_limits<double>::infinity(), hi = -lo;
    for (std::size_t i = 0; i < tags.size(); ++i) {
        need(caps[i] >= 0, Reason::PartialFaceContact);
        const auto& interval = heights[i][caps[i]];
        lo = std::max(lo, interval[0]-arithmetic);
        hi = std::min(hi, interval[1]+arithmetic);
    }
    need(lo <= hi, Reason::PartialFaceContact);
    const double z = std::midpoint(lo, hi);
    for (std::size_t i = 0; i < tags.size(); ++i) assembly.bodies[i].z[caps[i]] = z;
    for (auto& pad : assembly.contacts) {
        auto& patch = pad.contact.footprint;
        patch.lower.z = patch.upper.z = z;
        for (unsigned i = 0; i < 2; ++i) {
            const int cap = pad.bodies[i].capFaces[1] == patch.faceTags[i] ? 1 : 0;
            pad.bodies[i].z[cap] = z;
        }
    }
}
} // namespace

OcctPadAssembly admitOcctPadAssembly(const OcctModel& model, const std::vector<int>& tags,
                                     const OcctBoxContactOptions& options) noexcept {
    using namespace boxContact;
    OcctPadAssembly result;
    Context context{options, result.workUsed};
    std::string before;
    try {
        validate(options, context);
        need((tags.size() == 2 || tags.size() == 3) && model.solids().size() == tags.size(), Reason::InvalidRequest);
        for (int tag : tags) need(std::count(tags.begin(), tags.end(), tag) == 1, Reason::InvalidRequest);
        context.tick();
        before = snapshot(model, options.maximumSnapshotBytes);
        certify(model, tags, result, context);
        context.tick();
        result.reason = Reason::None;
    } catch (const Stop& stopped) { result.reason = stopped.reason; }
    catch (const Standard_OutOfMemory&) { result.reason = Reason::AllocationFailed; }
    catch (const std::bad_alloc&) { result.reason = Reason::AllocationFailed; }
    catch (...) { result.reason = Reason::InternalError; }
    if (!before.empty()) {
        result.sourceImmutabilityVerified = unchanged(model, before, options);
        if (!result.sourceImmutabilityVerified) result.reason = Reason::SourceChanged;
    }
    if (result.reason == Reason::None) {
        for (auto& pad : result.contacts) {
            pad.contact.admitted = pad.contact.sourceImmutabilityVerified = true;
            pad.contact.reason = Reason::None;
        }
        if (tags.size() == 2) result.measurements = result.contacts.front().contact.measurements;
    } else {
        if (result.sourceImmutabilityVerified && !result.contacts.empty()) {
            const auto& failed = result.contacts.back().contact.measurements;
            if (failed && (failed->gap > 0 || failed->overlapVolume > 0)) result.measurements = failed;
        }
        result.contacts.clear();
        result.bodies.clear();
    }
    return result;
}

OcctPadContact admitOcctPadContact(const OcctModel& model, int firstBodyTag, int secondBodyTag,
                                   const OcctBoxContactOptions& options) noexcept {
    OcctPadContact result;
    try {
        auto assembly = admitOcctPadAssembly(model, {firstBodyTag, secondBodyTag}, options);
        if (!assembly.contacts.empty()) result = std::move(assembly.contacts.front());
        result.contact.reason = assembly.reason;
        result.contact.workUsed = assembly.workUsed;
        result.contact.sourceImmutabilityVerified = assembly.sourceImmutabilityVerified;
        result.contact.measurements = assembly.measurements;
    } catch (const std::bad_alloc&) { result.contact.reason = OcctBoxContactReason::AllocationFailed; }
    result.contact.firstBodyTag = firstBodyTag;
    result.contact.secondBodyTag = secondBodyTag;
    return result;
}
} // namespace paacs::geo::detail
