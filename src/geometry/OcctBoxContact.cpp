// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "OcctBoxContact.hpp"
#include "OcctBoxContactInternal.hpp"
#include "OcctModelInternal.hpp"
#include "paacs/predicates/Predicates.hpp"
#include "paacs/topo/ElementTraits.hpp"
#include <BRepAlgoAPI_Common.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressIndicator.hxx>
#include <NCollection_List.hxx>
#include <Standard_OutOfMemory.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax2.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <set>
#include <streambuf>

namespace paacs::geo::detail {
namespace boxContact {
void need(bool value, Reason reason) { if (!value) throw Stop{reason}; }
bool finite(Vec3 p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
double coord(Vec3 p, int axis) { return axis == 0 ? p.x : axis == 1 ? p.y : p.z; }
void Context::tick(std::uint64_t count) {
    need(!options.cancellation || !options.cancellation->load(std::memory_order_relaxed), Reason::Cancelled);
    need(count <= options.maximumWork - work, Reason::BudgetExceeded);
    work += count;
}
class Progress final : public Message_ProgressIndicator {
public:
    explicit Progress(const std::atomic<bool>* flag) : flag_(flag) {}
protected:
    bool UserBreak() override { return flag_ && flag_->load(std::memory_order_relaxed); }
    void Show(const Message_ProgressScope&, bool) override {}
private:
    const std::atomic<bool>* flag_;
};
class Buffer final : public std::streambuf {
public:
    explicit Buffer(std::uint64_t maximum) : maximum_(maximum) {}
    std::string value;
protected:
    std::streamsize xsputn(const char* data, std::streamsize count) override {
        need(count >= 0 && static_cast<std::uint64_t>(count) <= maximum_ - value.size(), Reason::BudgetExceeded);
        value.append(data, static_cast<std::size_t>(count));
        return count;
    }
    int_type overflow(int_type c) override {
        if (traits_type::eq_int_type(c, traits_type::eof())) return traits_type::not_eof(c);
        const char b = traits_type::to_char_type(c);
        xsputn(&b, 1);
        return c;
    }
private:
    std::uint64_t maximum_;
};
std::string snapshot(const OcctModel& model, std::uint64_t maximum) {
    Buffer buffer(maximum);
    std::ostream stream(&buffer);
    stream.exceptions(std::ios::badbit | std::ios::failbit);
    BRepTools::Write(OcctModelAccess::shape(model), stream);
    return std::move(buffer.value);
}
void validate(const OcctBoxContactOptions& options, Context& context) {
    context.tick();
    need(options.maximumSnapshotBytes > 0, Reason::InvalidRequest);
    // Two snapshots plus string growth and bounded topology/staging storage.
    need(options.maximumSnapshotBytes <= options.maximumWorkingBytes / 8, Reason::BudgetExceeded);
}
TopoDS_Shape copy(const TopoDS_Shape& source, Context& context) {
    context.tick();
    BRepBuilderAPI_Copy operation;
    operation.Perform(source, true, false);
    context.tick();
    need(operation.IsDone(), Reason::NativeBooleanFailed);
    return operation.Shape();
}
TopoDS_Shape common(const TopoDS_Shape& first, const TopoDS_Shape& second, Context& context) {
    context.tick();
    BRepAlgoAPI_Common operation;
    NCollection_List<TopoDS_Shape> arguments, tools;
    arguments.Append(copy(first, context));
    tools.Append(copy(second, context));
    operation.SetArguments(arguments);
    operation.SetTools(tools);
    operation.SetNonDestructive(true);
    operation.SetRunParallel(false);
    occ::handle<Progress> progress = new Progress(context.options.cancellation);
    operation.Build(progress->Start());
    context.tick();
    need(operation.IsDone() && !operation.HasErrors(), Reason::NativeBooleanFailed);
    return operation.Shape();
}
double volume(const TopoDS_Shape& shape) {
    GProp_GProps properties;
    BRepGProp::VolumeProperties(shape, properties);
    return std::abs(properties.Mass());
}
double area(const TopoDS_Shape& shape) {
    GProp_GProps properties;
    BRepGProp::SurfaceProperties(shape, properties);
    return std::abs(properties.Mass());
}
bool has(const TopoDS_Shape& shape, TopAbs_ShapeEnum kind) { return TopExp_Explorer(shape, kind).More(); }
const OcctBoxFrame& boxFrame(const OcctBoxContactOptions& options) {
    static const OcctBoxFrame world;
    return options.assemblyFrame ? options.assemblyFrame->frame : world;
}
int alignedAxis(Vec3 normal, const OcctBoxFrame& frame) {
    if (!finite(normal)) return -1;
    const double threshold = frame.identity ? 1e-14 : 2e-12;
    for (int axis = 0; axis < 3; ++axis) {
        if (std::abs(std::abs(normal.dot(frame.axes[axis])) - 1) <= threshold &&
            std::abs(normal.dot(frame.axes[(axis + 1) % 3])) <= threshold &&
            std::abs(normal.dot(frame.axes[(axis + 2) % 3])) <= threshold) return axis;
    }
    return -1;
}
bool exactCartesianCorners(const OcctModel& model, const GSolid& solid, Context& context) {
    std::array<std::array<double, 2>, 3> levels{};
    std::array<unsigned, 3> counts{};
    const auto faces = solid.boundaryFaceTags();
    need(faces.size() == 6, Reason::UnsupportedBody);
    for (int tag : faces) {
        context.tick();
        const auto loops = model.boundaryUses(tag);
        need(loops.size() == 1 && loops.front().edges.size() == 4, Reason::UnsupportedBody);
        for (const auto& use : loops.front().edges) {
            context.tick();
            const auto* vertex = model.vertex(use.startVertexTag);
            need(vertex && finite(vertex->position()), Reason::UnsupportedBody);
            for (int axis = 0; axis < 3; ++axis) {
                const double x = coord(vertex->position(), axis);
                auto& v = levels[axis];
                auto& n = counts[axis];
                if (std::find(v.begin(), v.begin()+n, x) != v.begin()+n) continue;
                if (n == 2) return false;
                v[n++] = x;
            }
        }
    }
    return counts == std::array<unsigned, 3>{2,2,2};
}
OcctBoxAssemblyFrame assemblyFrame(const OcctModel& model, const std::vector<const GSolid*>& solids, Context& context) {
    OcctBoxAssemblyFrame result;
    auto& frame = result.frame;
    need(!solids.empty(), Reason::InvalidRequest);
    const auto faces = solids.front()->boundaryFaceTags();
    need(faces.size() == 6, Reason::UnsupportedBody);
    std::array<Vec3, 6> normals;
    bool worldAligned = true;
    for (std::size_t i = 0; i < faces.size(); ++i) {
        context.tick();
        const auto* descriptor = model.surfaceDescriptor(faces[i]);
        need(descriptor && descriptor->kind == SurfaceKind::Plane && finite(descriptor->axis),
             Reason::UnsupportedBody);
        normals[i] = descriptor->axis.normalized();
        worldAligned &= alignedAxis(normals[i], frame) >= 0;
    }
    // A nominal quarter-turn can leave sin/cos roundoff in the actual CAD
    // corners. Only take the exact world route if every box is Cartesian in
    // the imported coordinates themselves.
    if (worldAligned && std::all_of(solids.begin(), solids.end(),
        [&](const GSolid* solid) { return exactCartesianCorners(model, *solid, context); })) return result;

    frame.identity = false;
    frame.axes[0] = normals.front();
    const auto second = std::find_if(normals.begin() + 1, normals.end(),
        [&](Vec3 normal) { return std::abs(frame.axes[0].dot(normal)) < 2e-12; });
    need(second != normals.end(), Reason::UnsupportedBody);
    frame.axes[2] = frame.axes[0].cross(*second).normalized();
    frame.axes[1] = frame.axes[2].cross(frame.axes[0]).normalized();
    const auto firstLoop = model.boundaryUses(faces.front());
    need(firstLoop.size() == 1 && firstLoop.front().edges.size() == 4, Reason::UnsupportedBody);
    const auto* origin = model.vertex(firstLoop.front().edges.front().startVertexTag);
    need(origin && finite(origin->position()), Reason::UnsupportedBody);
    frame.origin = origin->position();

    // Derive the plane uncertainty from the imported planar vertices. STEP
    // decimal precision and dot products can spread four coplanar corners
    // over several representable coordinates in the local frame.
    need(solids.size() <= context.options.maximumWorkingBytes / (12 * sizeof(OcctBoxAssemblyFrame::Plane)),
         Reason::BudgetExceeded);
    double magnitude = 0, spread = 0;
    for (const auto* solid : solids) {
        const auto sides = solid->boundaryFaceTags();
        need(sides.size() == 6, Reason::UnsupportedBody);
        for (int tag : sides) {
            context.tick();
            const auto* descriptor = model.surfaceDescriptor(tag);
            need(descriptor && descriptor->kind == SurfaceKind::Plane, Reason::UnsupportedBody);
            const int axis = alignedAxis(descriptor->axis, frame);
            need(axis >= 0, Reason::UnsupportedBody);
            const auto loops = model.boundaryUses(tag);
            need(loops.size() == 1 && loops.front().outer && loops.front().edges.size() == 4, Reason::UnsupportedBody);
            double lo = std::numeric_limits<double>::infinity(), hi = -lo;
            for (const auto& use : loops.front().edges) {
                context.tick();
                const auto* vertex = model.vertex(use.startVertexTag);
                need(vertex && finite(vertex->position()), Reason::UnsupportedBody);
                const Vec3 p = vertex->position();
                const auto local = frame.toLocal(p);
                magnitude = std::max({magnitude, std::abs(local.x), std::abs(local.y), std::abs(local.z)});
                const double at = coord(local, axis);
                need(std::isfinite(at), Reason::UnsupportedBody);
                lo = std::min(lo, at);
                hi = std::max(hi, at);
            }
            spread = std::max(spread, hi - lo);
            result.planes[axis].push_back({lo, hi, 0});
        }
    }
    // Never use the CAD modeling tolerance to weld planes. Bound the
    // permissible coordinate correction even for poorly conditioned models.
    constexpr double maximumRoundoffMm = 1e-10;
    const double arithmetic = 32 * std::numeric_limits<double>::epsilon() * magnitude;
    frame.roundoff = arithmetic + 4 * spread;
    need(frame.roundoff <= maximumRoundoffMm, Reason::UnsupportedBody);
    for (int axis = 0; axis < 3; ++axis) {
        auto& planes = result.planes[axis];
        std::sort(planes.begin(), planes.end(), [&](const auto& a, const auto& b) {
            context.tick();
            return a.lower < b.lower;
        });
        std::size_t count = 0;
        for (std::size_t first = 0; first < planes.size();) {
            const double lower = planes[first].lower - arithmetic;
            double upper = planes[first].upper + arithmetic;
            double commonLower = lower, commonUpper = upper;
            std::size_t next = first + 1;
            for (; next < planes.size(); ++next) {
                context.tick();
                const double lo = planes[next].lower - arithmetic, hi = planes[next].upper + arithmetic;
                if (lo > upper) break;
                // Every merged face must support the same plane. A chain of
                // overlapping intervals without a common point is ambiguous.
                commonLower = std::max(commonLower, lo);
                commonUpper = std::min(commonUpper, hi);
                need(commonLower <= commonUpper, Reason::UnsupportedBody);
                upper = std::max(upper, hi);
            }
            planes[count++] = {lower, upper, std::midpoint(commonLower, commonUpper)};
            first = next;
        }
        planes.resize(count);
        auto& margin = frame.containmentRoundoff[axis];
        margin = frame.roundoff;
        for (std::size_t i = 1; i < planes.size(); ++i)
            margin = std::min(margin, 0.25 * (planes[i].coordinate - planes[i-1].coordinate));
    }
    return result;
}
Vec3 canonicalCorner(Vec3 world, const OcctBoxContactOptions& options) {
    const auto& frame = boxFrame(options);
    if (frame.identity) return world;
    const auto local = frame.toLocal(world);
    std::array<double, 3> out{};
    for (int axis = 0; axis < 3; ++axis) {
        const auto& planes = options.assemblyFrame->planes[axis];
        const double at = coord(local, axis);
        const auto it = std::lower_bound(planes.begin(), planes.end(), at,
            [](const auto& plane, double x) { return plane.upper < x; });
        need(it != planes.end() && it->lower <= at, Reason::UnsupportedBody);
        out[axis] = it->coordinate;
    }
    return {out[0], out[1], out[2]};
}
struct Box {
    int tag = -1;
    Vec3 lower{1e300, 1e300, 1e300}, upper{-1e300, -1e300, -1e300};
    double cadVolume = 0;
    std::array<const GVertex*, 8> corners{};
    std::set<int> faceTags;
    std::array<int, 6> sideTags{};
    TopoDS_Shape native;
};
Box certify(const OcctModel& model, int tag, Context& context) {
    const auto& frame = boxFrame(context.options);
    const auto* solid = model.solid(tag);
    need(solid != nullptr, Reason::InvalidRequest);
    Box result;
    result.tag = tag;
    result.native = OcctModelAccess::solid(model, tag);
    result.cadVolume = model.volume(tag);
    need(std::isfinite(result.cadVolume) && result.cadVolume > 0, Reason::UnsupportedBody);
    std::set<int> edges, vertices;
    const auto faces = solid->boundaryFaceTags();
    need(faces.size() == 6, Reason::UnsupportedBody);
    for (int faceTag : faces) {
        context.tick();
        need(result.faceTags.insert(faceTag).second, Reason::UnsupportedBody);
        const auto* face = model.face(faceTag);
        need(face && face->kind() == SurfaceKind::Plane, Reason::UnsupportedBody);
        const auto loops = model.boundaryUses(faceTag);
        need(loops.size() == 1 && loops.front().outer && loops.front().edges.size() == 4, Reason::UnsupportedBody);
        for (const auto& use : loops.front().edges) {
            context.tick();
            const auto* edge = model.edge(use.edgeTag);
            need(edge && edge->kind() == CurveKind::Line && !use.seam && !use.degenerated, Reason::UnsupportedBody);
            edges.insert(use.edgeTag);
            vertices.insert(use.startVertexTag);
            vertices.insert(use.endVertexTag);
        }
    }
    need(edges.size() == 12 && vertices.size() == 8, Reason::UnsupportedBody);
    for (int vertexTag : vertices) {
        context.tick();
        const auto* vertex = model.vertex(vertexTag);
        need(vertex && finite(vertex->position()), Reason::UnsupportedBody);
        const auto p = canonicalCorner(vertex->position(), context.options);
        result.lower = {std::min(result.lower.x, p.x), std::min(result.lower.y, p.y), std::min(result.lower.z, p.z)};
        result.upper = {std::max(result.upper.x, p.x), std::max(result.upper.y, p.y), std::max(result.upper.z, p.z)};
    }
    const auto span = result.upper - result.lower;
    need(finite(span) && span.x > 0 && span.y > 0 && span.z > 0, Reason::UnsupportedBody);
    for (int vertexTag : vertices) {
        context.tick();
        const auto* vertex = model.vertex(vertexTag);
        const auto p = canonicalCorner(vertex->position(), context.options);
        unsigned mask = 0;
        for (int axis = 0; axis < 3; ++axis) {
            // Every vertex must identify one of the eight distinct corners.
            need(coord(p, axis) == coord(result.lower, axis) || coord(p, axis) == coord(result.upper, axis), Reason::UnsupportedBody);
            if (coord(p, axis) == coord(result.upper, axis)) mask |= 1U << axis;
        }
        need(result.corners[mask] == nullptr, Reason::UnsupportedBody);
        result.corners[mask] = vertex;
    }
    std::set<int> sides;
    for (int faceTag : result.faceTags) {
        context.tick();
        const auto* descriptor = model.surfaceDescriptor(faceTag);
        need(descriptor && finite(descriptor->axis) && finite(descriptor->origin), Reason::UnsupportedBody);
        const int normalAxis = alignedAxis(descriptor->axis, frame);
        need(normalAxis >= 0, Reason::UnsupportedBody);
        const auto at = coord(frame.toLocal(descriptor->origin), normalAxis);
        const bool high = std::abs(at - coord(result.upper, normalAxis)) < std::abs(at - coord(result.lower, normalAxis));
        need(std::abs(at - coord(high ? result.upper : result.lower, normalAxis)) <= model.tolerance(2, faceTag), Reason::UnsupportedBody);
        const int side = 2 * normalAxis + high;
        need(sides.insert(side).second, Reason::UnsupportedBody);
        result.sideTags[side] = faceTag;
    }
    const double expected = span.x * span.y * span.z;
    need(std::isfinite(expected) && expected > 0 && std::abs(expected - result.cadVolume) <= expected * 1e-10, Reason::UnsupportedBody);
    context.tick();
    const Vec3 p = frame.toWorld(result.lower), x = frame.axes[0], z = frame.axes[2];
    const gp_Ax2 placement(gp_Pnt(p.x,p.y,p.z), gp_Dir(z.x,z.y,z.z), gp_Dir(x.x,x.y,x.z));
    const auto ideal = BRepPrimAPI_MakeBox(placement, span.x, span.y, span.z).Shape();
    const double commonVolume = volume(common(result.native, ideal, context));
    need(std::isfinite(commonVolume) && std::abs(commonVolume - expected) <= expected * 1e-10, Reason::UnsupportedBody);
    return result;
}
TopoDS_Shape skin(const TopoDS_Shape& source, Context& context) {
    const auto owned = copy(source, context);
    BRep_Builder builder;
    TopoDS_Compound result;
    builder.MakeCompound(result);
    for (TopExp_Explorer face(owned, TopAbs_FACE); face.More(); face.Next()) {
        context.tick();
        builder.Add(result, face.Current());
    }
    return result;
}
OcctBoxGridSource gridSource(const OcctModel& model, const Box& box, Context& context) {
    OcctBoxGridSource source{box.lower, box.upper, {}};
    source.frame = boxFrame(context.options);
    auto& block = source.block;
    block.volumeClassification = {3, box.tag};
    const auto& hex = topo::traits(topo::ElementType::Hex8);
    for (unsigned i = 0; i < hex.cornerCount; ++i) {
        const auto p = hex.refCoords[i];
        const unsigned mask = unsigned(p.x > 0) + 2 * unsigned(p.y > 0) + 4 * unsigned(p.z > 0);
        block.vertexClassifications[i] = {0, box.corners[mask]->tag()};
    }
    // Collect actual CAD edge tags by endpoint pair, independent of wire winding.
    std::map<std::pair<int, int>, int> edges;
    for (const int face : box.faceTags)
        for (const auto& wire : model.boundaryUses(face))
            for (const auto& edge : wire.edges) {
                context.tick();
                edges[std::minmax(edge.startVertexTag, edge.endVertexTag)] = edge.edgeTag;
            }
    for (unsigned i = 0; i < hex.edgeCount; ++i) {
        const auto e = hex.edges[i];
        const auto found = edges.find(std::minmax(block.vertexClassifications[e.a].tag,
                                                 block.vertexClassifications[e.b].tag));
        need(found != edges.end(), Reason::UnsupportedBody);
        block.edgeClassifications[i] = {1, found->second};
    }
    // StructuredBlockFace order is -Z, +Z, -Y, +X, +Y, -X.
    constexpr std::array<int, 6> sides{4, 5, 2, 1, 3, 0};
    for (std::size_t i = 0; i < sides.size(); ++i)
        block.boundaryClassifications[i] = {2, box.sideTags[sides[i]]};
    return source;
}
OcctBoxGridSource certifyIndependentBox(const OcctModel& model, int tag, Context& context) {
    const auto* solid = model.solid(tag);
    need(solid != nullptr, Reason::InvalidRequest);
    auto frame = assemblyFrame(model, {solid}, context);
    auto options = context.options;
    options.assemblyFrame = &frame;
    Context local{options, context.work};
    return gridSource(model, certify(model, tag, local), local);
}

NativeCadBoxInterface measureBoxes(const Box& first, const Box& second) {
    NativeCadBoxInterface result{{first.tag, second.tag}};
    std::array<double, 3> distances{};
    double volume = 1;
    unsigned touchingAxes = 0;
    for (int axis = 0; axis < 3; ++axis) {
        const double span = std::min(coord(first.upper, axis), coord(second.upper, axis)) -
                            std::max(coord(first.lower, axis), coord(second.lower, axis));
        distances[axis] = std::max(0., -span);
        volume *= std::max(0., span);
        touchingAxes += span == 0;
    }
    result.gap = std::hypot(distances[0], distances[1], distances[2]);
    result.overlapVolume = volume;
    need(std::isfinite(result.gap) && std::isfinite(volume), Reason::GeometryError);
    if (result.gap > 0) result.relation = "gap";
    else if (touchingAxes == 0) {
        need(volume > 0, Reason::GeometryError);
        result.relation = "material_overlap";
    } else if (touchingAxes == 1) result.relation = "face_contact";
    else if (touchingAxes == 2) result.relation = "edge_contact";
    else result.relation = "point_contact";
    return result;
}
OcctBoxFootprint contactFootprint(const Box& first, const Box& second, bool allowPartial) {
    OcctBoxFootprint patch;
    patch.lower = {std::max(first.lower.x, second.lower.x), std::max(first.lower.y, second.lower.y),
                   std::max(first.lower.z, second.lower.z)};
    patch.upper = {std::min(first.upper.x, second.upper.x), std::min(first.upper.y, second.upper.y),
                   std::min(first.upper.z, second.upper.z)};
    double area = 1;
    for (int axis = 0; axis < 3; ++axis) {
        const bool firstHigh = coord(first.upper, axis) == coord(second.lower, axis);
        if (firstHigh || coord(second.upper, axis) == coord(first.lower, axis)) {
            need(patch.normalAxis < 0, Reason::PartialFaceContact);
            patch.normalAxis = axis;
            patch.faceTags = {first.sideTags[2 * axis + firstHigh], second.sideTags[2 * axis + !firstHigh]};
            continue;
        }
        const double loA = coord(first.lower, axis), hiA = coord(first.upper, axis);
        const double loB = coord(second.lower, axis), hiB = coord(second.upper, axis);
        const double lo = coord(patch.lower, axis), hi = coord(patch.upper, axis);
        const double span = hi - lo;
        need(span > 0, Reason::PartialFaceContact);
        area *= span;
        patch.wholeFaces[0] &= lo == loA && hi == hiA;
        patch.wholeFaces[1] &= lo == loB && hi == hiB;
    }
    need(patch.normalAxis >= 0 && std::isfinite(area) && area > 0, Reason::PartialFaceContact);
    need(allowPartial || !patch.needsImprint(), Reason::PartialFaceContact);
    patch.area = area;
    return patch;
}
bool unchanged(const OcctModel& model, const std::string& before, const OcctBoxContactOptions& options) noexcept {
    if (before.empty()) return false;
    try { return snapshot(model, options.maximumSnapshotBytes) == before; }
    catch (...) { return false; }
}
} // namespace boxContact
using namespace boxContact;

OcctBoxAssemblyFrameOutcome prepareOcctBoxAssemblyFrame(const OcctModel& model,
    const OcctBoxContactOptions& options) noexcept {
    OcctBoxAssemblyFrameOutcome result;
    Context context{options, result.workUsed};
    try {
        validate(options, context);
        result.assembly = assemblyFrame(model, model.solids(), context);
        result.reason = Reason::None;
    } catch (const Stop& stopped) { result.reason = stopped.reason; }
    catch (const Standard_OutOfMemory&) { result.reason = Reason::AllocationFailed; }
    catch (const std::bad_alloc&) { result.reason = Reason::AllocationFailed; }
    catch (...) { result.reason = Reason::InternalError; }
    return result;
}

struct OcctBoxCertificateSession::Impl {
    struct Entry {
        Box box;
        std::uint64_t work = 0;
    };
    static constexpr std::size_t maximumEntries = 256;
    static constexpr std::uint64_t reservedEntryBytes = maximumEntries * 1024;
    Impl(const OcctModel& model, const std::string& bytes, const OcctBoxAssemblyFrame* axes)
        : model(&model), identity(model.identity()), source(bytes), frame(axes) {}

    const OcctModel* model;
    std::uint64_t identity;
    std::string source;
    const OcctBoxAssemblyFrame* frame;
    std::map<int,Entry> entries;
};

OcctBoxCertificateSession::OcctBoxCertificateSession() noexcept = default;
OcctBoxCertificateSession::~OcctBoxCertificateSession() = default;

struct OcctBoxCertificateAccess {
    using Cache = OcctBoxCertificateSession::Impl;

    static Cache* bind(const OcctModel& model, const std::string& before,
                       const OcctBoxContactOptions& options) {
        if (!options.certificateSession) return nullptr;
        auto& cache = options.certificateSession->impl_;
        // Reserve a bounded share of the existing snapshot/staging allowance.
        const auto allowance = options.maximumWorkingBytes / 8;
        if (allowance < Cache::reservedEntryBytes ||
            before.capacity() > allowance - Cache::reservedEntryBytes) {
            cache.reset();
            return nullptr;
        }
        if (cache && (cache->model != &model || cache->identity != model.identity() ||
                      cache->source != before || cache->frame != options.assemblyFrame))
            cache.reset();
        if (!cache) {
            try { cache = std::make_unique<Cache>(model, before, options.assemblyFrame); }
            catch (const std::bad_alloc&) { return nullptr; }
        }
        return cache.get();
    }

    static Box certifiedBox(Cache* cache, const OcctModel& model, int tag, Context& context) {
        if (!cache) return certify(model, tag, context);
        const auto found = cache->entries.find(tag);
        if (found != cache->entries.end() &&
            found->second.work <= context.options.maximumWork - context.work) {
            context.tick(found->second.work);
            return found->second.box;
        }
        const auto start = context.work;
        auto box = certify(model, tag, context);
        if (cache->entries.size() < Cache::maximumEntries) {
            try { cache->entries.try_emplace(tag, Cache::Entry{box, context.work - start}); }
            catch (const std::bad_alloc&) { /* Retain the certificate for this call only. */ }
        }
        return box;
    }

    static void discard(const OcctBoxContactOptions& options) noexcept {
        if (options.certificateSession) options.certificateSession->impl_.reset();
    }
};

OcctBoxFaceContactOutcome admitOcctBoxFaceContact(const OcctModel& model, int firstBodyTag,
    int secondBodyTag, const OcctBoxContactOptions& options) noexcept {
    OcctBoxFaceContactOutcome result;
    result.firstBodyTag = firstBodyTag;
    result.secondBodyTag = secondBodyTag;
    Context context{options, result.workUsed};
    std::string before;
    try {
        validate(options, context);
        need(firstBodyTag != secondBodyTag, Reason::InvalidRequest);
        context.tick(); before = snapshot(model, options.maximumSnapshotBytes);
        auto* certificates = OcctBoxCertificateAccess::bind(model, before, options);
        const auto first = OcctBoxCertificateAccess::certifiedBox(certificates, model, firstBodyTag, context);
        const auto second = OcctBoxCertificateAccess::certifiedBox(certificates, model, secondBodyTag, context);
        result.measurements = measureBoxes(first, second);
        need(result.measurements->gap == 0, Reason::PartialFaceContact);
        need(result.measurements->overlapVolume == 0, Reason::MaterialOverlap);
        const auto material = common(first.native, second.native, context);
        need(!has(material, TopAbs_SOLID), Reason::MaterialOverlap);
        result.footprint = contactFootprint(first, second, options.allowPartialFace);
        result.footprint.frame = boxFrame(options);
        if (!result.footprint.needsImprint())
            result.expectedFullFaceArea = result.footprint.area;
        if (result.footprint.needsImprint() || options.requireGridSources)
            result.gridSources = {gridSource(model, first, context), gridSource(model, second, context)};
        const auto nativeSkin = common(skin(first.native, context), skin(second.native, context), context);
        need(has(nativeSkin, TopAbs_FACE), Reason::PartialFaceContact);
        context.tick(); result.nativeSkinArea = area(nativeSkin);
        need(std::isfinite(result.nativeSkinArea) && result.nativeSkinArea > 0 &&
            std::abs(result.nativeSkinArea - result.footprint.area) <= 1e-10 * result.footprint.area, Reason::GeometryError);
        context.tick(); result.sourceImmutabilityVerified = unchanged(model, before, options);
        need(result.sourceImmutabilityVerified, Reason::SourceChanged);
        context.tick(); result.admitted = true; result.reason = Reason::None;
    } catch (const Stop& stopped) { result.reason = stopped.reason; }
    catch (const Standard_OutOfMemory&) { result.reason = Reason::AllocationFailed; }
    catch (const std::bad_alloc&) { result.reason = Reason::AllocationFailed; }
    catch (...) { result.reason = Reason::InternalError; }
    if (!result.admitted && !before.empty()) {
        result.sourceImmutabilityVerified = unchanged(model, before, options);
        if (result.reason == Reason::SourceChanged || !result.sourceImmutabilityVerified)
            OcctBoxCertificateAccess::discard(options);
    }
    return result;
}

OcctBoxCornerEvaluationOutcome evaluateOcctBoxContactCorners(const OcctModel& model,
    int bodyTag, const OcctBoxContactOptions& options, mesh::Mesh& destination) noexcept {
    OcctBoxCornerEvaluationOutcome result;
    Context context{options, result.workUsed};
    std::string before;
    try {
        validate(options, context);
        need(destination.nodeCount() == 8 && destination.cellCount() == 18 &&
            destination.countCells(mesh::CellType::Tet4) == 6 && destination.countCells(mesh::CellType::Tri3) == 12, Reason::UnsupportedResolution);
        context.tick(); before = snapshot(model, options.maximumSnapshotBytes);
        auto* certificates = OcctBoxCertificateAccess::bind(model, before, options);
        const auto box = OcctBoxCertificateAccess::certifiedBox(certificates, model, bodyTag, context);
        result.cadVolume = box.cadVolume;
        auto local = destination;
        std::set<int> evaluated;
        for (Index i = 0; i < local.nodeCount(); ++i) {
            context.tick();
            const auto cls = local.nodeClass(i);
            need(cls.dim == 0 && finite(local.node(i)), Reason::UnsupportedResolution);
            const GVertex* vertex = nullptr;
            for (const auto* candidate : box.corners) if (candidate->tag() == cls.tag) vertex = candidate;
            need(vertex && evaluated.insert(cls.tag).second, Reason::InvalidMesh);
            const double correction = (local.node(i) - vertex->position()).norm();
            need(std::isfinite(correction) && correction <= std::max(8 * model.tolerance(0, cls.tag), 1e-9), Reason::GeometryError);
            result.maximumEndpointCorrection = std::max(result.maximumEndpointCorrection, correction);
            local.setNode(i, vertex->position());
            ++result.evaluatedVertices;
            context.tick(); need(model.solid(bodyTag)->isInside(local.node(i)), Reason::GeometryError);
            ++result.nativeInclusionSamples;
        }
        std::set<int> coveredFaces;
        for (Index i = 0; i < local.cellCount(); ++i) {
            context.tick();
            const auto& cell = local.cell(i);
            const auto* ids = local.cellNodes(i);
            const int count = mesh::nodesPerCell(cell.type);
            need(count == 3 || count == 4, Reason::InvalidMesh);
            Vec3 center{};
            for (int j = 0; j < count; ++j) {
                need(ids[j] >= 0 && ids[j] < local.nodeCount(), Reason::InvalidMesh);
                center = center + local.node(ids[j]);
            }
            center = center / static_cast<double>(count);
            if (cell.type == mesh::CellType::Tet4) {
                need(cell.onEntity == mesh::Classification{3, bodyTag}, Reason::InvalidMesh);
                context.tick();
                need(predicates::orient3d(local.node(ids[0]), local.node(ids[1]), local.node(ids[2]), local.node(ids[3])) == predicates::Sign::Positive, Reason::InvalidMesh);
                context.tick(); need(model.solid(bodyTag)->isInside(center), Reason::GeometryError);
                ++result.nativeInclusionSamples;
            } else {
                need(cell.type == mesh::CellType::Tri3 && cell.onEntity.dim == 2 && box.faceTags.contains(cell.onEntity.tag), Reason::InvalidMesh);
                coveredFaces.insert(cell.onEntity.tag);
                const auto* face = model.face(cell.onEntity.tag);
                const double bound = std::max(8 * model.tolerance(2, cell.onEntity.tag), 1e-9);
                Vec2 uv; Vec3 point;
                context.tick(); need(face->projectPoint(center, uv, point), Reason::GeometryError);
                const double error = (point - center).norm();
                need(std::isfinite(error) && error <= bound, Reason::GeometryError);
                result.maximumBoundarySampleError = std::max(result.maximumBoundarySampleError, error);
                for (int j = 0; j < 3; ++j) {
                    context.tick(); need(face->projectPoint(local.node(ids[j]), uv, point), Reason::GeometryError);
                    const double nodeError = (point - local.node(ids[j])).norm();
                    need(std::isfinite(nodeError) && nodeError <= bound, Reason::GeometryError);
                    result.maximumBoundaryNodeError = std::max(result.maximumBoundaryNodeError, nodeError);
                }
            }
        }
        need(coveredFaces == box.faceTags, Reason::InvalidMesh);
        mesh::LinearVolumeAuditLimits limits;
        limits.maximumFaceUses = 36;
        limits.maximumTemporaryBytes = options.maximumWorkingBytes / 8;
        limits.cancellation = options.cancellation;
        context.tick(36); result.audit = mesh::auditLinearVolumeBoundary(local, limits);
        need(!result.audit.cancelled, Reason::Cancelled);
        need(!result.audit.budgetExceeded, Reason::BudgetExceeded);
        need(!result.audit.allocationFailed, Reason::AllocationFailed);
        need(result.audit.complete && result.audit.valid, Reason::InvalidMesh);
        context.tick(18); result.quality = algo::analyzeMixedMeshQuality(local);
        need(!result.quality.allocationFailed, Reason::AllocationFailed);
        need(result.quality.complete && result.quality.valid, Reason::InvalidMesh);
        result.meshVolume = result.quality.totalVolume;
        need(std::isfinite(result.meshVolume) && std::abs(result.meshVolume - result.cadVolume) <= result.cadVolume * 1e-10, Reason::GeometryError);
        context.tick(); result.sourceImmutabilityVerified = unchanged(model, before, options);
        need(result.sourceImmutabilityVerified, Reason::SourceChanged);
        context.tick(); destination.swap(local);
        result.published = true; result.destinationUnchanged = false; result.reason = Reason::None;
    } catch (const Stop& stopped) { result.reason = stopped.reason; }
    catch (const Standard_OutOfMemory&) { result.reason = Reason::AllocationFailed; }
    catch (const std::bad_alloc&) { result.reason = Reason::AllocationFailed; }
    catch (...) { result.reason = Reason::InternalError; }
    if (!result.published && !before.empty()) {
        result.sourceImmutabilityVerified = unchanged(model, before, options);
        if (result.reason == Reason::SourceChanged || !result.sourceImmutabilityVerified)
            OcctBoxCertificateAccess::discard(options);
    }
    return result;
}

const char* occtBoxContactReasonName(OcctBoxContactReason reason) noexcept {
    switch (reason) {
    case Reason::None: return "none";
    case Reason::InvalidRequest: return "invalid_request";
    case Reason::UnsupportedBody: return "unsupported_body";
    case Reason::PartialFaceContact: return "partial_face_contact";
    case Reason::MaterialOverlap: return "material_overlap";
    case Reason::NativeBooleanFailed: return "native_boolean_failed";
    case Reason::GeometryError: return "geometry_error";
    case Reason::UnsupportedResolution: return "unsupported_resolution";
    case Reason::InvalidMesh: return "invalid_mesh";
    case Reason::BudgetExceeded: return "budget_exceeded";
    case Reason::Cancelled: return "cancelled";
    case Reason::AllocationFailed: return "allocation_failed";
    case Reason::SourceChanged: return "source_changed";
    case Reason::InternalError: return "internal_error";
    }
    return "internal_error";
}
} // namespace paacs::geo::detail
