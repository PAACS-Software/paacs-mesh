// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctMesher.hpp"
#include "OcctModelInternal.hpp"
#include "paacs/geometry/OcctBoundary.hpp"
#include "OcctStarMesher.hpp"
#include "OcctStageTrace.hpp"
#include "OcctPartitionMesher.hpp"
#include "OcctRecoveryMesher.hpp"
#include "OcctFrontMesher.hpp"
#include "OcctBoundaryInternal.hpp"
#include "OcctContactCylinder.hpp"
#include "OcctBoxContact.hpp"
#include "OcctPadContact.hpp"
#include "OcctPadGrid.hpp"
#include "paacs/topo/ElementTraits.hpp"
#include "OcctQueryContext.hpp"
#include "OcctContactAssembly.hpp"
#include "OcctContactComponents.hpp"
#include "OcctNativeSweep.hpp"
#include "OcctPairedShell.hpp"
#include "OcctPrimitiveRecognition.hpp"
#include "paacs/bnd/TetFacetGeometry.hpp"
#include "paacs/topo/ElementTraits.hpp"
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRep_Tool.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <GProp_GProps.hxx>
#include <Standard_OutOfMemory.hxx>
#include <TopExp_Explorer.hxx>
#include <NCollection_List.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <algorithm>
#include <bit>
#include <array>
#include <chrono>
#include <cmath>
#include <map>
#include <string_view>
#include <limits>
#include <set>
#include <type_traits>
#include <tuple>

namespace paacs::geo {
namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
struct PhaseTimer {
    double& seconds;Clock::time_point started=Clock::now();bool active=true;
    explicit PhaseTimer(double& value):seconds(value){}
    void finish() noexcept {if(active){seconds+=elapsed(started);active=false;}}
    ~PhaseTimer(){finish();}
};
struct Stop { NativeCadMeshReason reason; };
void need(bool ok, NativeCadMeshReason reason) { if(!ok) throw Stop{reason}; }
bool finite(double x) { return std::isfinite(x); }
bool finite(Vec3 p) { return finite(p.x)&&finite(p.y)&&finite(p.z); }
double mass(const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::VolumeProperties(s,g); return std::abs(g.Mass()); }
Vec3 vec(const gp_Pnt& p) { return {p.X(),p.Y(),p.Z()}; }
gp_Ax2 axes(const algo::PrimitiveShape& s) {
    return {gp_Pnt(s.origin.x,s.origin.y,s.origin.z), gp_Dir(s.axis.x,s.axis.y,s.axis.z),
            gp_Dir(s.xDirection.x,s.xDirection.y,s.xDirection.z)};
}
struct View final : Model {
    const OcctModel& source; const GSolid* body;
    std::vector<const GFace*> fs; std::vector<const GEdge*> es; std::vector<const GVertex*> vs;
    View(const OcctModel& m,const GSolid* s):source(m),body(s) {
        std::set<int> edges, vertices;
        for(int tag:s->boundaryFaceTags()) {
            fs.push_back(m.face(tag));
            for(const auto& loop:m.boundaryUses(tag)) for(const auto& use:loop.edges) {
                edges.insert(use.edgeTag); vertices.insert(use.startVertexTag); vertices.insert(use.endVertexTag);
            }
        }
        for(int tag:edges) es.push_back(m.edge(tag));
        for(int tag:vertices) if(tag>=0) vs.push_back(m.vertex(tag));
    }
    std::vector<const GVertex*> vertices() const override{return vs;}
    std::vector<const GEdge*> edges() const override{return es;}
    std::vector<const GFace*> faces() const override{return fs;}
    std::vector<const GSolid*> solids() const override{return {body};}
    const GVertex* vertex(int t) const override{return source.vertex(t);}
    const GEdge* edge(int t) const override{return source.edge(t);}
    const GFace* face(int t) const override{return source.face(t);}
    const GSolid* solid(int t) const override{return source.solid(t);}
};
struct Work {
    const NativeCadMeshOptions& o; std::uint64_t count=0;
    void tick(std::uint64_t n=1) { need(n<=o.maximumValidationWork-count,NativeCadMeshReason::BudgetExceeded);count+=n;
        if(o.geometry.cancellation&&o.geometry.cancellation->load(std::memory_order_relaxed)) throw Stop{NativeCadMeshReason::Cancelled}; }
};
struct Recognition {
    algo::PrimitiveShape shape;
    std::map<int,int> faces; // Primitive face identity -> imported face identity.
    bool analytic = false;
};

bool hollowElbow(const algo::PrimitiveShape& shape) {
    return shape.kind == algo::PrimitiveKind::Elbow && shape.innerRadius > 0;
}

void validateHexRequest(const NativeCadMeshOptions& options) {
    const auto& h = *options.hex;
    need(h.method == CadHexMethod::Mapped || h.method == CadHexMethod::Swept,
         NativeCadMeshReason::InvalidRequest);
    need(!h.curved || (h.method == CadHexMethod::Swept && h.quadratic),
         NativeCadMeshReason::UnsupportedControl);
    need(h.sourceFaceTag >= -1 && h.targetFaceTag >= -1 &&
         (h.sourceFaceTag < 0 || h.sourceFaceTag != h.targetFaceTag) &&
         h.maximumAdjacentRatio >= 1 && finite(h.maximumAdjacentRatio) &&
         std::all_of(h.endToStartRatios.begin(), h.endToStartRatios.end(),
                     [](double ratio) { return ratio > 0 && finite(ratio); }) &&
         std::all_of(h.divisions.begin(), h.divisions.end(),
                     [](std::uint32_t count) { return count <= 1'000'000; }),
         NativeCadMeshReason::InvalidRequest);
    need(!options.useSpatialSizing && !options.useAdvancingInteriorFront.has_value() &&
         options.sizeBoxes.empty() && options.faceSizes.empty() &&
         !options.geometry.spatialField && options.geometry.bodyControls.empty() &&
         options.geometry.strategy == algo::GeometryStrategy::Auto &&
         options.geometry.maximumElementSizeRatio == 0 && options.geometry.warningElementSizeRatio == 0 &&
         options.minimumSize == 0 && !options.geometry.usePlanarSurfaceRecovery &&
         options.recoveryMode == NativeCadRecoveryMode::Standard &&
         !options.allowCentroidsWithinChordTolerance && !options.optimizeProfileInterior &&
         !options.useLongitudinalRecovery && !options.deferDiscardedNativeFacetChecks &&
         !options.useNativeKernelAdmission && !options.useLocalPartitionRecovery &&
         !options.useAdaptiveTetRecovery && !options.useLiveMaterialRecovery &&
         !options.improveNativeTetQuality && !options.improveNativeSurfaceSpacing &&
         !options.useRegularSurfaceFront && !options.improveRegularMeshQuality.has_value() &&
         !options.curvaturePointsPerTurn && !options.useTrimmedRayWitnesses &&
         !options.useThinRegionOrdering && !options.useLocalDelaunayRefinement &&
         !options.initialTopologyQuality.has_value() && !options.allowNativeSourceFallback &&
         !options.recoverBoundaryBeforeInteriorSites &&
         (h.method != CadHexMethod::Swept || h.endToStartRatios[1] == 1),
         NativeCadMeshReason::UnsupportedControl);
}

std::vector<double> configureAnnularHex(const Recognition& recognized,
    const NativeCadMeshOptions& options, algo::PrimitiveMeshingOptions& primitive,
    NativeCadHexReport& report) {
    const auto& control = *options.hex;
    const bool bend = hollowElbow(recognized.shape);
    need(recognized.analytic && (recognized.shape.kind == algo::PrimitiveKind::Tube || bend) &&
         recognized.faces.contains(2) && recognized.faces.contains(3),
         NativeCadMeshReason::UnsupportedBody);
    const int first = recognized.faces.at(2), last = recognized.faces.at(3);
    const bool reversed = control.sourceFaceTag == last || control.targetFaceTag == first;
    report.sourceFaceTag = reversed ? last : first;
    report.targetFaceTag = reversed ? first : last;
    need((control.sourceFaceTag < 0 || control.sourceFaceTag == report.sourceFaceTag) &&
         (control.targetFaceTag < 0 || control.targetFaceTag == report.targetFaceTag),
         NativeCadMeshReason::UnsupportedControl);

    using Mode = algo::StructuredAxisGrowthMode;
    primitive.annularHex = algo::PrimitiveAnnularHexControl{
        control.divisions[0], control.divisions[1],
        {Mode::EndToStartCellWidthRatio, control.endToStartRatios[0], control.maximumAdjacentRatio}};
    primitive.maximumAxialGrowth = control.maximumAdjacentRatio;
    // With no bend division count the primitive uses the outer bend radius
    // to meet both angular chord and volume requirements automatically.
    if (bend && !control.divisions[2]) {
        need(control.endToStartRatios[2] == 1, NativeCadMeshReason::UnsupportedControl);
        return {};
    }
    const double length = bend ? recognized.shape.majorRadius * recognized.shape.sweepAngle :
                                 recognized.shape.height;
    const double count = control.divisions[2] ? static_cast<double>(control.divisions[2]) :
        std::ceil(length / primitive.targetSize);
    need(count >= 1 && count <= 1'000'000, NativeCadMeshReason::BudgetExceeded);
    const auto cells = static_cast<std::uint32_t>(count);
    need(static_cast<std::uint64_t>(cells) + 1 <= primitive.maximumNodes &&
         static_cast<std::uint64_t>(cells) + 1 <= primitive.maximumWorkingBytes / (2 * sizeof(double)),
         NativeCadMeshReason::BudgetExceeded);
    const algo::StructuredAxisGrowth growth{
        Mode::EndToStartCellWidthRatio, control.endToStartRatios[2], control.maximumAdjacentRatio};
    auto positions = algo::buildStructuredAxisDistribution(cells, growth);
    need(positions.reason != algo::StructuredGrowthReason::AllocationFailed,
         NativeCadMeshReason::AllocationFailed);
    need(positions.valid, NativeCadMeshReason::UnsupportedControl);
    if (reversed) {
        std::reverse(positions.boundaries.begin(), positions.boundaries.end());
        for (double& value : positions.boundaries) value = 1 - value;
    }
    for (double& value : positions.boundaries) value *= length;
    return std::move(positions.boundaries);
}

NativeCadMeshReason hexElevationFailure(algo::Hex27Reason reason) {
    switch (reason) {
    case algo::Hex27Reason::BudgetExceeded: return NativeCadMeshReason::BudgetExceeded;
    case algo::Hex27Reason::Cancelled: return NativeCadMeshReason::Cancelled;
    case algo::Hex27Reason::AllocationFailed: return NativeCadMeshReason::AllocationFailed;
    case algo::Hex27Reason::UncertifiedJacobian: return NativeCadMeshReason::GeometryError;
    default: return NativeCadMeshReason::MeshingFailed;
    }
}

double curvedHexBoundaryError(const OcctModel& model, const mesh::Mesh& value,
                              double tolerance, Work& work) {
    double error = 0;
    const auto& reference = topo::traits(topo::ElementType::Quad9);
    for (Index i = 0; i < value.cellCount(); ++i) {
        work.tick();
        const auto& face = value.cell(i);
        if (face.type != mesh::CellType::Quad9) continue;
        const auto* nodes = value.cellNodes(i);
        auto check = [&](Vec3 sample) {
            work.tick();
            Vec3 projection;
            need(closestPointOnOcctFace(model, face.onEntity.tag, sample, projection),
                 NativeCadMeshReason::GeometryError);
            const double distance = (sample - projection).norm();
            need(finite(distance) && distance <= tolerance, NativeCadMeshReason::GeometryError);
            error = std::max(error, distance);
        };
        for (std::size_t j = 4; j < 9; ++j) check(value.node(nodes[j]));
        constexpr std::array<std::array<double, 2>, 4> samples{{
            {.25, .5}, {.75, .5}, {.5, .25}, {.5, .75}}};
        auto shape = [](double t) {
            return std::array{(2 * t - 1) * (t - 1), 4 * t * (1 - t), t * (2 * t - 1)};
        };
        for (const auto& t : samples) {
            const auto u = shape(t[0]), v = shape(t[1]);
            const auto origin = value.node(nodes[0]);
            Vec3 delta{};
            for (std::size_t j = 0; j < reference.nodeCount; ++j) {
                const auto p = reference.refCoords[j];
                const auto weight = u[static_cast<std::size_t>(p.x + 1)] *
                                    v[static_cast<std::size_t>(p.y + 1)];
                delta = delta + (value.node(nodes[j]) - origin) * weight;
            }
            check(origin + delta);
        }
    }
    return error;
}

Recognition recognize(const OcctModel& m,const View& v,const NativeCadMeshOptions& options,Work* budget=nullptr) {
    const double relativeTolerance = options.geometry.relativeRecognitionTolerance;
    if(budget)budget->tick(v.fs.size()+v.es.size()+v.vs.size()+1);
    Recognition r;
    std::vector<const GFace*> curved, planes;
    for(auto f:v.fs) (f->kind()==SurfaceKind::Plane?planes:curved).push_back(f);
    if(curved.empty()) return r;
    need(curved.size()<=2,NativeCadMeshReason::UnsupportedBody);
    const auto* d=m.surfaceDescriptor(curved.front()->tag());
    need(d&&finite(d->origin)&&finite(d->axis)&&finite(d->xDirection),NativeCadMeshReason::UnsupportedBody);
    if (curved.size() == 2 && d->kind == SurfaceKind::Torus) {
        const auto* other = m.surfaceDescriptor(curved.back()->tag());
        need(options.elements == algo::PrimitiveElements::HexDominant && planes.size() == 2 &&
             other && other->kind == SurfaceKind::Torus, NativeCadMeshReason::UnsupportedBody);
        if (other->radius > d->radius) {
            std::swap(curved.front(), curved.back());
            std::swap(d, other);
        }
        // Different angular parameter origins (and opposite axes) can describe
        // the same centerline. Build the sweep in the outer wall's frame.
        const double tolerance = d->majorRadius * relativeTolerance;
        need(other->radius > 0 && other->radius < d->radius && d->radius < d->majorRadius &&
             (other->origin-d->origin).norm() <= tolerance &&
             std::abs(other->majorRadius-d->majorRadius) <= tolerance &&
             other->axis.cross(d->axis).norm() <= relativeTolerance, NativeCadMeshReason::UnsupportedBody);
        r.shape.innerRadius = other->radius;
        r.faces[4] = curved.back()->tag();
    }
    r.shape.origin=d->origin; r.shape.axis=d->axis; r.shape.xDirection=d->xDirection;
    r.shape.radius=d->radius; r.faces[1]=curved.front()->tag();
    if(d->kind==SurfaceKind::Torus) {
        need(planes.empty()||planes.size()==2,NativeCadMeshReason::UnsupportedBody);
        r.shape.kind=algo::PrimitiveKind::Torus; r.shape.majorRadius=d->majorRadius;
        if(!planes.empty()) {
            const double begin=d->parameterLower.u, angle=d->parameterUpper.u-begin;
            need(finite(begin)&&finite(angle)&&angle>relativeTolerance&&angle<2*std::numbers::pi-relativeTolerance,
                 NativeCadMeshReason::UnsupportedBody);
            const Vec3 y=d->axis.cross(d->xDirection);
            r.shape.xDirection=d->xDirection*std::cos(begin)+y*std::sin(begin);
            r.shape.kind=algo::PrimitiveKind::Elbow;r.shape.sweepAngle=angle;
            const Vec3 startTangent=d->axis.cross(r.shape.xDirection);
            const Vec3 endRadial=d->xDirection*std::cos(begin+angle)+y*std::sin(begin+angle);
            const Vec3 endTangent=d->axis.cross(endRadial);
            // Match both oriented cap planes by their complete major-circle
            // endpoint locations. The subsequent BRep common proves the trims.
            for(auto f:planes) {
                const auto* cap=m.surfaceDescriptor(f->tag());need(cap!=nullptr,NativeCadMeshReason::UnsupportedBody);
                if (r.shape.innerRadius > 0)
                    need(m.boundaryUses(f->tag()).size() == 2, NativeCadMeshReason::UnsupportedBody);
                const Vec3 startCenter=d->origin+r.shape.xDirection*d->majorRadius;
                const Vec3 endCenter=d->origin+endRadial*d->majorRadius;
                const double tolerance=std::max(m.tolerance(2,f->tag()),d->majorRadius*relativeTolerance);
                // At 180 degrees both supporting planes coincide. The centroid
                // of the trimmed disk or annulus identifies its physical end.
                GProp_GProps properties;
                BRepGProp::SurfaceProperties(detail::OcctModelAccess::face(m,f->tag()),properties);
                const auto center = vec(properties.CentreOfMass());
                const bool start=std::abs(cap->axis.dot(startTangent))>1-relativeTolerance&&
                    (center-startCenter).norm()<=tolerance;
                const bool end=std::abs(cap->axis.dot(endTangent))>1-relativeTolerance&&
                    (center-endCenter).norm()<=tolerance;
                need(start!=end&&r.faces.emplace(start?2:3,f->tag()).second,NativeCadMeshReason::UnsupportedBody);
            }
        }
    } else {
        need(d->kind==SurfaceKind::Cylinder||d->kind==SurfaceKind::Cone,NativeCadMeshReason::UnsupportedBody);
        need(planes.size()==2||(planes.size()==1&&d->kind==SurfaceKind::Cone),NativeCadMeshReason::UnsupportedBody);
        double low=1e300, high=-1e300;
        for(auto vert:v.vs) { const double z=(vert->position()-d->origin).dot(d->axis); low=std::min(low,z); high=std::max(high,z); }
        need(finite(low)&&finite(high)&&high>low,NativeCadMeshReason::RecognitionFailed);
        r.shape.height=high-low; r.shape.origin=d->origin+d->axis*low;
        for(auto f:planes) {
            const auto* cap=m.surfaceDescriptor(f->tag());
            need(cap&&std::abs(cap->axis.dot(d->axis))>1-relativeTolerance,NativeCadMeshReason::UnsupportedBody);
            const double z=(cap->origin-d->origin).dot(d->axis);
            const int role=std::abs(z-low)<std::abs(z-high)?2:3;
            need(r.faces.emplace(role,f->tag()).second,NativeCadMeshReason::UnsupportedBody);
        }
        if(d->kind==SurfaceKind::Cylinder) {
            r.shape.kind=algo::PrimitiveKind::Cylinder;
            if(curved.size()==2) {
                const auto* inner=m.surfaceDescriptor(curved.back()->tag());
                need(inner&&inner->kind==SurfaceKind::Cylinder&&
                     std::abs(inner->axis.dot(d->axis))>1-relativeTolerance&&
                     (inner->origin-d->origin).cross(d->axis).norm()<std::max(m.tolerance(2,curved.front()->tag()),d->radius*relativeTolerance),
                     NativeCadMeshReason::UnsupportedBody);
                r.shape.kind=algo::PrimitiveKind::Tube;
                if(inner->radius>r.shape.radius) { r.shape.innerRadius=r.shape.radius; r.shape.radius=inner->radius;
                    r.faces[4]=r.faces[1]; r.faces[1]=curved.back()->tag(); }
                else { r.shape.innerRadius=inner->radius; r.faces[4]=curved.back()->tag(); }
            }
        } else {
            need(curved.size()==1,NativeCadMeshReason::UnsupportedBody);
            double a=d->radius+low*std::tan(d->semiAngle), b=d->radius+high*std::tan(d->semiAngle);
            if(a<b) { std::swap(a,b); r.shape.origin=d->origin+d->axis*high; r.shape.axis=d->axis*-1;
                std::swap(r.faces[2],r.faces[3]); }
            r.shape.radius=a; r.shape.endRadius=b;
            const double tol=std::max(m.tolerance(2,curved.front()->tag()),a*relativeTolerance);
            r.shape.kind=std::abs(b)<=tol?algo::PrimitiveKind::Cone:algo::PrimitiveKind::Frustum;
            if(r.shape.kind==algo::PrimitiveKind::Cone) r.faces.erase(3);
        }
    }
    TopoDS_Shape expected;
    if(r.shape.kind==algo::PrimitiveKind::Torus||r.shape.kind==algo::PrimitiveKind::Elbow) {
        expected=r.shape.kind==algo::PrimitiveKind::Torus?
            BRepPrimAPI_MakeTorus(axes(r.shape),r.shape.majorRadius,r.shape.radius).Shape():
            BRepPrimAPI_MakeTorus(axes(r.shape),r.shape.majorRadius,r.shape.radius,r.shape.sweepAngle).Shape();
        if (hollowElbow(r.shape)) {
            const auto bore = BRepPrimAPI_MakeTorus(axes(r.shape), r.shape.majorRadius,
                                                    r.shape.innerRadius, r.shape.sweepAngle).Shape();
            BRepAlgoAPI_Cut wall(expected, bore);
            need(wall.IsDone(), NativeCadMeshReason::RecognitionFailed);
            expected = wall.Shape();
        }
    }
    else if(r.shape.kind==algo::PrimitiveKind::Cone||r.shape.kind==algo::PrimitiveKind::Frustum)
        expected=BRepPrimAPI_MakeCone(axes(r.shape),r.shape.radius,
            r.shape.kind==algo::PrimitiveKind::Cone?0:r.shape.endRadius,r.shape.height).Shape();
    else {
        expected=BRepPrimAPI_MakeCylinder(axes(r.shape),r.shape.radius,r.shape.height).Shape();
        if(r.shape.kind==algo::PrimitiveKind::Tube) {
            BRepAlgoAPI_Cut cut(expected,BRepPrimAPI_MakeCylinder(axes(r.shape),r.shape.innerRadius,r.shape.height).Shape());
            need(cut.IsDone(),NativeCadMeshReason::RecognitionFailed); expected=cut.Shape();
        }
    }
    const double volume=m.volume(v.body->tag()), expectedVolume=mass(expected);
    const double volumeTolerance=std::min(1e-8,100*relativeTolerance);
    need(volume>0&&std::abs(expectedVolume-volume)<=volume*volumeTolerance,NativeCadMeshReason::UnsupportedBody);
    // OCCT's convenience constructor builds in destructive mode. Recognition
    // must not add pcurves or change tolerances on the imported snapshot.
    BRepAlgoAPI_Common common;
    NCollection_List<TopoDS_Shape> arguments, tools;
    arguments.Append(detail::OcctModelAccess::solid(m,v.body->tag()));
    tools.Append(expected);
    common.SetArguments(arguments); common.SetTools(tools);
    if(budget)budget->tick();
    common.SetNonDestructive(true); common.Build();
    if(budget)budget->tick();
    need(common.IsDone()&&std::abs(mass(common.Shape())-volume)<=volume*volumeTolerance,NativeCadMeshReason::RecognitionFailed);
    r.analytic=true; return r;
}
bool structuredCapability(const OcctModel& model,const NativeCadMeshOptions& o,
                          NativeCadRouteResolutionReport& receipt,Work& work) {
    receipt.reason="native_field_or_explicit_controls";
    if(o.construction.resourcePolicy!=CadResourcePolicy::Normal||
       o.assemblyPolicy!=NativeCadAssemblyPolicy::ConformingDomain||o.useSpatialSizing||
       !o.faceSizes.empty()||!o.sizeBoxes.empty()||o.geometry.spatialField||!o.geometry.bodyControls.empty()||
       o.improveNativeSurfaceSpacing||o.useRegularSurfaceFront||o.curvaturePointsPerTurn||
       o.improveNativeTetQuality||o.useLocalDelaunayRefinement||o.useLiveMaterialRecovery)
        return false;
    // Invalid requests retain the ordinary admission path and its diagnostics.
    if(!(o.geometry.targetSize>0&&finite(o.geometry.targetSize)&&o.maximumChordError>=0&&finite(o.maximumChordError)&&
         o.maximumRelativeVolumeError>0&&o.maximumRelativeVolumeError<1&&finite(o.maximumRelativeVolumeError)&&
         o.geometry.relativeRecognitionTolerance>0&&o.geometry.relativeRecognitionTolerance<1e-3&&
         o.maximumValidationWork>0&&o.geometry.maximumMeshingWork>0&&o.maximumPrimitiveWorkingBytes>0))return false;
    const auto began=Clock::now();receipt.preflightAttempted=true;
    const auto finish=[&]{receipt.preflightWork=work.count;receipt.preflightSeconds=elapsed(began);};
    try {
        work.tick();const auto solids=model.solids();
        need(solids.size()==1,NativeCadMeshReason::UnsupportedBody);
        View view(model,solids.front());
        const auto entities=view.fs.size()+view.es.size()+view.vs.size();
        need(entities<=o.geometry.maximumAnalysisWork&&entities<=o.maximumPrimitiveWorkingBytes/128,
             NativeCadMeshReason::BudgetExceeded);
        work.tick(entities);
        const bool planar=std::all_of(view.fs.begin(),view.fs.end(),[](const auto* face){return face->kind()==SurfaceKind::Plane;});
        if(!planar){
            const auto recognized=recognize(model,view,o,&work);
            if(recognized.analytic){
                receipt.candidate=algo::primitiveKindName(recognized.shape.kind);
                receipt.wholeBodyVerified=true;receipt.reason="verified_whole_body_primitive";
                receipt.fallbackChordLimit=o.maximumChordError>0?o.maximumChordError:.0025*recognized.shape.radius;
                finish();return true;
            }
        }else{
            auto geometry=o.geometry;
            geometry.maximumAnalysisWork=std::min(geometry.maximumAnalysisWork,o.maximumValidationWork-work.count);
            algo::GeometryBodyControl control;control.solidTag=solids.front()->tag();control.elements=algo::GeometryElements::Tet4;
            geometry.bodyControls={control};
            const auto analysis=algo::analyzeGeometryStrategies(view,geometry);
            const bool exhausted=analysis.work>o.maximumValidationWork-work.count;
            need(analysis.work<=UINT64_MAX-work.count,NativeCadMeshReason::InternalError);
            work.count+=analysis.work;
            if(exhausted)throw Stop{NativeCadMeshReason::BudgetExceeded};
            work.tick(0);
            if(analysis.reason==algo::GeometryReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
            if(analysis.reason==algo::GeometryReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
            if(analysis.reason==algo::GeometryReason::AnalysisBudget)throw Stop{NativeCadMeshReason::BudgetExceeded};
            if(analysis.complete&&analysis.reason==algo::GeometryReason::None&&analysis.bodies.size()==1){
                const auto strategy=analysis.bodies.front().strategy;
                if(strategy==algo::GeometryStrategy::MappedHex8||strategy==algo::GeometryStrategy::LinearPrismSweep){
                    receipt.candidate=algo::geometryStrategyName(strategy);
                    receipt.wholeBodyVerified=true;receipt.reason="verified_whole_body_mapped_or_sweep";
                    finish();return true;
                }
            }
        }
        receipt.reason="no_verified_structured_capability";finish();return false;
    }catch(const Stop& stopped){
        finish();
        if(stopped.reason==NativeCadMeshReason::UnsupportedBody||stopped.reason==NativeCadMeshReason::RecognitionFailed){
            receipt.reason="no_verified_structured_capability";return false;
        }
        throw;
    }catch(...){finish();throw;}
}
struct BodyRange { int tag; Index begin, end; };
struct ContactTriangle { std::array<Vec3,3> p; Vec3 lo,hi; };
struct ContactBox { Vec3 lo,hi; std::size_t begin,end,left=0,right=0; };
bool boxesOverlap(Vec3 a,Vec3 b,Vec3 c,Vec3 d) {
    return a.x<=d.x&&c.x<=b.x&&a.y<=d.y&&c.y<=b.y&&a.z<=d.z&&c.z<=b.z;
}
double coord(Vec3 p,int axis){return axis==0?p.x:axis==1?p.y:p.z;}
struct ContactTree {
    std::vector<ContactTriangle> triangles; std::vector<ContactBox> boxes;
    std::size_t build(std::size_t begin,std::size_t end,Work& work) {
        work.tick(end-begin);ContactBox box{{1e300,1e300,1e300},{-1e300,-1e300,-1e300},begin,end};
        for(std::size_t i=begin;i<end;++i){const auto& t=triangles[i];
            box.lo={std::min(box.lo.x,t.lo.x),std::min(box.lo.y,t.lo.y),std::min(box.lo.z,t.lo.z)};
            box.hi={std::max(box.hi.x,t.hi.x),std::max(box.hi.y,t.hi.y),std::max(box.hi.z,t.hi.z)};}
        const auto id=boxes.size();boxes.push_back(box);
        if(end-begin>8){const auto span=box.hi-box.lo;int axis=span.y>span.x?1:0;if(span.z>coord(span,axis))axis=2;
            const auto mid=begin+(end-begin)/2;
            std::nth_element(triangles.begin()+begin,triangles.begin()+mid,triangles.begin()+end,
                [axis](const auto& a,const auto& b){return coord(a.lo+a.hi,axis)<coord(b.lo+b.hi,axis);});
            const auto left=build(begin,mid,work),right=build(mid,end,work);boxes[id].left=left;boxes[id].right=right;}
        return id;
    }
};
ContactTree contactTree(const mesh::Mesh& m,BodyRange range,Work& work) {
    std::uint64_t count=0;for(Index i=range.begin;i<range.end;++i){work.tick();const auto& c=m.cell(i);
        if(c.onEntity.dim==2){need(c.type==mesh::CellType::Tri3,NativeCadMeshReason::UnsupportedControl);++count;}}
    need(count>0&&count<=work.o.maximumPrimitiveWorkingBytes/(2*(sizeof(ContactTriangle)+2*sizeof(ContactBox))),NativeCadMeshReason::BudgetExceeded);
    ContactTree tree;tree.triangles.reserve(count);tree.boxes.reserve(2*count);
    for(Index i=range.begin;i<range.end;++i)if(m.cell(i).onEntity.dim==2){
        const auto* ids=m.cellNodes(i);ContactTriangle t{{m.node(ids[0]),m.node(ids[1]),m.node(ids[2])}};
        t.lo={std::min({t.p[0].x,t.p[1].x,t.p[2].x}),std::min({t.p[0].y,t.p[1].y,t.p[2].y}),std::min({t.p[0].z,t.p[1].z,t.p[2].z})};
        t.hi={std::max({t.p[0].x,t.p[1].x,t.p[2].x}),std::max({t.p[0].y,t.p[1].y,t.p[2].y}),std::max({t.p[0].z,t.p[1].z,t.p[2].z})};tree.triangles.push_back(t);}
    tree.build(0,count,work);return tree;
}
void auditSeparateContact(const ContactTree& a,std::size_t ai,const ContactTree& b,std::size_t bi,
                         Work& work,std::uint64_t& pairs,
                         std::vector<bool>* matchedA=nullptr,std::vector<bool>* matchedB=nullptr,
                         double* matchedArea=nullptr,std::uint64_t* matchedCount=nullptr) {
    work.tick();const auto& x=a.boxes[ai];const auto& y=b.boxes[bi];
    if(!boxesOverlap(x.lo,x.hi,y.lo,y.hi))return;
    if(x.left){auditSeparateContact(a,x.left,b,bi,work,pairs,matchedA,matchedB,matchedArea,matchedCount);auditSeparateContact(a,x.right,b,bi,work,pairs,matchedA,matchedB,matchedArea,matchedCount);return;}
    if(y.left){auditSeparateContact(a,ai,b,y.left,work,pairs,matchedA,matchedB,matchedArea,matchedCount);auditSeparateContact(a,ai,b,y.right,work,pairs,matchedA,matchedB,matchedArea,matchedCount);return;}
    for(std::size_t i=x.begin;i<x.end;++i)for(std::size_t j=y.begin;j<y.end;++j){work.tick();const auto& p=a.triangles[i];const auto& q=b.triangles[j];
        if(!boxesOverlap(p.lo,p.hi,q.lo,q.hi))continue;++pairs;
        if(matchedA){
            std::array<int,3> permutation{-1,-1,-1};
            for(int u=0;u<3;++u)for(int v=0;v<3;++v)
                if(p.p[u].x==q.p[v].x&&p.p[u].y==q.p[v].y&&p.p[u].z==q.p[v].z)permutation[u]=v;
            if(permutation[0]>=0&&permutation[1]>=0&&permutation[2]>=0){
                const int inversions=(permutation[0]>permutation[1])+(permutation[0]>permutation[2])+(permutation[1]>permutation[2]);
                need((inversions%2)==1&&!(*matchedA)[i]&&!(*matchedB)[j],NativeCadMeshReason::UnresolvedBodyInterface);
                (*matchedA)[i]=true;(*matchedB)[j]=true;
                const double area=(p.p[1]-p.p[0]).cross(p.p[2]-p.p[0]).norm()*.5;
                need(area>0&&finite(area),NativeCadMeshReason::GeometryError);
                *matchedArea+=area;++*matchedCount;continue;
            }
        }
        need(!bnd::tet_facet_detail::trianglesOpenIntersect(p.p,q.p)&&
             !bnd::tet_facet_detail::coplanarTrianglesHaveAreaOverlap(p.p,q.p),NativeCadMeshReason::UnresolvedBodyInterface);
    }
}
detail::OcctBoxContactOptions boxContactOptions(const NativeCadMeshOptions& o,const Work& work,
    detail::OcctBoxCertificateSession* certificates) {
    need(o.maximumPrimitiveWorkingBytes>=8,NativeCadMeshReason::BudgetExceeded);
    detail::OcctBoxContactOptions options;
    options.maximumWork=o.maximumValidationWork-work.count;
    options.maximumWorkingBytes=o.maximumPrimitiveWorkingBytes;
    options.maximumSnapshotBytes=std::min<std::uint64_t>(64ULL*1024*1024,o.maximumPrimitiveWorkingBytes/8);
    options.cancellation=o.geometry.cancellation;
    options.certificateSession=certificates;
    return options;
}
void checkBoxContactFailure(detail::OcctBoxContactReason reason) {
    if(reason==detail::OcctBoxContactReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
    if(reason==detail::OcctBoxContactReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
    if(reason==detail::OcctBoxContactReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
    if(reason==detail::OcctBoxContactReason::SourceChanged||reason==detail::OcctBoxContactReason::InternalError)throw Stop{NativeCadMeshReason::InternalError};
}

void requireAutomaticHex8Imprint(const NativeCadMeshOptions& options) {
    const auto& h = *options.hex;
    need(!h.quadratic && h.divisions == std::array<std::uint32_t,3>{} &&
         h.endToStartRatios == std::array<double,3>{1,1,1}, NativeCadMeshReason::UnsupportedControl);
}

std::vector<detail::OcctBoxFaceContactOutcome> prepareMappedContacts(
    const OcctModel& model, const std::vector<const GSolid*>& solids,
    detail::OcctBoxCertificateSession* certificates, NativeCadHexReport& report,
    std::optional<detail::OcctPadAssembly>& turnedPads, Work& work) {
    std::vector<detail::OcctBoxFaceContactOutcome> contacts;
    const auto prepared = detail::prepareOcctBoxAssemblyFrame(model, boxContactOptions(work.o, work, certificates));
    work.tick(prepared.workUsed);
    checkBoxContactFailure(prepared.reason);
    if (prepared.reason == detail::OcctBoxContactReason::UnsupportedBody && (solids.size() == 2 || solids.size() == 3)) {
        std::vector<int> tags;
        for (const auto* solid : solids) tags.push_back(solid->tag());
        turnedPads = detail::admitOcctPadAssembly(model, tags, boxContactOptions(work.o, work, certificates));
        work.tick(turnedPads->workUsed);
        checkBoxContactFailure(turnedPads->reason);
        if (turnedPads->sourceImmutabilityVerified) report.boxInterface = turnedPads->measurements;
        need(turnedPads->reason == detail::OcctBoxContactReason::None && turnedPads->sourceImmutabilityVerified &&
             turnedPads->contacts.size() == solids.size() - 1, NativeCadMeshReason::UnresolvedBodyInterface);
        requireAutomaticHex8Imprint(work.o);
        for (const auto& patch : turnedPads->contacts) contacts.push_back(patch.contact);
        return contacts;
    }
    need(prepared.reason == detail::OcctBoxContactReason::None, NativeCadMeshReason::UnresolvedBodyInterface);
    const auto memory = work.o.maximumPrimitiveWorkingBytes;
    need(solids.size() <= memory / sizeof(std::size_t), NativeCadMeshReason::BudgetExceeded);
    std::vector<std::size_t> parent(solids.size());
    for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = i;
    auto component = [&](std::size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    std::size_t components = solids.size();
    struct Gap { std::size_t first, second; double distance; };
    std::vector<Gap> gaps;
    for (std::size_t i = 0; i < solids.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            work.tick();
            auto options = boxContactOptions(work.o, work, certificates);
            options.allowPartialFace = true;
            options.assemblyFrame = &prepared.assembly;
            options.requireGridSources = solids.size() > 2 || !prepared.assembly.frame.identity;
            auto contact = detail::admitOcctBoxFaceContact(model, solids[j]->tag(), solids[i]->tag(), options);
            work.tick(contact.workUsed);
            checkBoxContactFailure(contact.reason);
            if (!contact.admitted) {
                if (contact.sourceImmutabilityVerified) report.boxInterface = contact.measurements;
                // A pair can be apart while both solids touch a third body.
                need(solids.size() > 2 && contact.sourceImmutabilityVerified && contact.measurements &&
                     contact.reason == detail::OcctBoxContactReason::PartialFaceContact &&
                     contact.measurements->gap > 0, NativeCadMeshReason::UnresolvedBodyInterface);
                if (component(i) != component(j)) {
                    need(gaps.size() < memory / (4 * sizeof(Gap)), NativeCadMeshReason::BudgetExceeded);
                    gaps.push_back({j, i, contact.measurements->gap});
                }
                report.boxInterface.reset();
                continue;
            }
            need(contact.sourceImmutabilityVerified, NativeCadMeshReason::UnresolvedBodyInterface);
            if (solids.size() == 2) report.boxInterface = contact.measurements;
            if (contact.footprint.needsImprint()) requireAutomaticHex8Imprint(work.o);
            const auto a = component(i), b = component(j);
            if (a != b) {
                parent[a] = b;
                --components;
            }
            need(contacts.size() < memory / (4 * sizeof(contact)), NativeCadMeshReason::BudgetExceeded);
            contacts.push_back(std::move(contact));
        }
    }
    if (components > 1) {
        // Report the smallest actual separation between disconnected components.
        for (const auto& gap : gaps) {
            work.tick();
            if (component(gap.first) != component(gap.second) &&
                (!report.boxInterface || gap.distance < report.boxInterface->gap))
                report.boxInterface = NativeCadBoxInterface{{solids[gap.first]->tag(), solids[gap.second]->tag()},
                                                           "gap", gap.distance, 0};
        }
        throw Stop{NativeCadMeshReason::UnresolvedBodyInterface};
    }
    return contacts;
}

struct MappedHexJoin {
    // Unused nodes have no parent. Shared nodes form sets whose representative
    // retains the most specific original CAD classification at that coordinate.
    std::vector<Index> parent;
    std::vector<Index> remap;
    std::vector<bool> discard;

    Index root(Index node, Work& work) {
        if (parent[node] == kInvalidIndex) return node;
        while (parent[node] != node) {
            work.tick();
            parent[node] = parent[parent[node]];
            node = parent[node];
        }
        return node;
    }

    void join(const mesh::Mesh& mesh, Index left, Index right, Work& work) {
        Index keep = root(left, work), remove = root(right, work);
        if (keep == remove) return;
        if (mesh.nodeClass(remove).dim < mesh.nodeClass(keep).dim) std::swap(keep, remove);
        parent[keep] = keep;
        parent[remove] = keep;
    }
};

NativeCadHexInterface matchMappedHexPatch(const mesh::Mesh& mesh, const std::vector<BodyRange>& ranges,
                                          const detail::OcctBoxFaceContactOutcome& contact, Index patchId,
                                          const detail::OcctPadContact* turnedPad, MappedHexJoin& join,
                                          std::uint64_t remaining, Work& work) {
    const double nativeArea = contact.nativeSkinArea;
    need(nativeArea > 0 && finite(nativeArea), NativeCadMeshReason::UnresolvedBodyInterface);
    NativeCadHexInterface result;
    result.bodyTags = {contact.firstBodyTag, contact.secondBodyTag};
    result.faceTags = contact.footprint.faceTags;
    using PointKey = std::array<double, 3>;
    using QuadKey = std::array<PointKey, 4>;
    auto key = [&](const Index* nodes) {
        QuadKey result{};
        for (std::size_t i = 0; i < result.size(); ++i) {
            const Vec3 p = mesh.node(nodes[i]);
            result[i] = {p.x, p.y, p.z};
        }
        return result;
    };
    constexpr auto entryBytes = sizeof(std::pair<const QuadKey, Index>) + 4 * sizeof(void*);
    std::map<QuadKey, Index> faces;
    const auto& patch = contact.footprint;
    const auto onPatch = [&](const QuadKey& quad) {
        if (turnedPad) {
            // The extruded grid divides each cap along every footprint edge.
            // The interior of each convex quad is on exactly one side of the outline.
            Vec2 center{};
            for (const auto& p : quad) {
                const auto local = turnedPad->frame.toLocal({p[0], p[1], p[2]});
                center = center + Vec2{local.x, local.y} * 0.25;
            }
            const auto& polygon = turnedPad->overlap;
            for (std::size_t i = 0; i < polygon.size(); ++i) {
                const auto edge = polygon[(i + 1) % polygon.size()] - polygon[i];
                const auto delta = center - polygon[i];
                if (edge.u * delta.v < edge.v * delta.u) return false;
            }
            return true;
        }
        if (!patch.needsImprint()) return true;
        return std::all_of(quad.begin(), quad.end(), [&](const PointKey& p) {
            const auto local = patch.frame.toLocal({p[0], p[1], p[2]});
            const auto& error = patch.frame.containmentRoundoff;
            return local.x >= patch.lower.x - error[0] && local.x <= patch.upper.x + error[0] &&
                   local.y >= patch.lower.y - error[1] && local.y <= patch.upper.y + error[1] &&
                   local.z >= patch.lower.z - error[2] && local.z <= patch.upper.z + error[2];
        });
    };
    // Keep the contained pad as the tie-breaker for equal CAD dimensions.
    const unsigned primary = !patch.wholeFaces[0] && patch.wholeFaces[1] ? 1 : 0;
    auto range = [&](int tag) -> const BodyRange& {
        work.tick(ranges.size());
        const auto it = std::find_if(ranges.begin(), ranges.end(), [tag](const BodyRange& r) { return r.tag == tag; });
        need(it != ranges.end(), NativeCadMeshReason::InternalError);
        return *it;
    };
    const auto& first = range(result.bodyTags[primary]);
    const auto& second = range(result.bodyTags[1-primary]);
    for (Index i = first.begin; i < first.end; ++i) {
        work.tick();
        if (mesh.cell(i).type != mesh::CellType::Quad4 ||
            mesh.cell(i).onEntity.tag != contact.footprint.faceTags[primary]) continue;
        auto sorted = key(mesh.cellNodes(i));
        if (!onPatch(sorted)) continue;
        std::sort(sorted.begin(), sorted.end());
        need(remaining >= entryBytes, NativeCadMeshReason::BudgetExceeded);
        remaining -= entryBytes;
        need(faces.emplace(sorted, i).second, NativeCadMeshReason::UnresolvedBodyInterface);
    }
    for (Index i = second.begin; i < second.end; ++i) {
        work.tick();
        const auto& face = mesh.cell(i);
        if (face.type != mesh::CellType::Quad4 || face.onEntity.tag != contact.footprint.faceTags[1-primary]) continue;
        const auto* right = mesh.cellNodes(i);
        const auto ordered = key(right);
        if (!onPatch(ordered)) continue;
        auto sorted = ordered;
        std::sort(sorted.begin(), sorted.end());
        const auto match = faces.find(sorted);
        need(match != faces.end(), NativeCadMeshReason::UnresolvedBodyInterface);
        const auto leftCell = match->second;
        const auto* left = mesh.cellNodes(leftCell);
        const auto reference = key(left);
        const auto start = static_cast<std::size_t>(
            std::find(reference.begin(), reference.end(), ordered[0]) - reference.begin());
        need(start < 4 && !join.discard[leftCell] && !join.discard[i],
             NativeCadMeshReason::UnresolvedBodyInterface);
        for (std::size_t k = 0; k < ordered.size(); ++k) {
            const auto j = (start + 4 - k) % 4;
            need(ordered[k] == reference[j], NativeCadMeshReason::UnresolvedBodyInterface);
            join.join(mesh, left[j], right[k], work);
            // Until compaction the remap array counts each original node once
            // per patch, including nodes used by a second contact at a junction.
            if (join.remap[right[k]] != patchId) {
                join.remap[right[k]] = patchId;
                ++result.sharedNodes;
            }
        }
        const auto a = mesh.node(right[0]);
        const auto b = mesh.node(right[1]);
        const auto c = mesh.node(right[2]);
        const auto d = mesh.node(right[3]);
        const double area = 0.5 * ((b - a).cross(c - a).norm() + (c - a).cross(d - a).norm());
        need(area > 0 && finite(area), NativeCadMeshReason::GeometryError);
        result.area += area;
        join.discard[leftCell] = join.discard[i] = true;
        ++result.sharedQuads;
    }
    need(result.sharedQuads > 0 && result.sharedQuads == faces.size() &&
         finite(result.area) && std::abs(result.area - nativeArea) <= 1e-10 * nativeArea,
         NativeCadMeshReason::UnresolvedBodyInterface);
    return result;
}

void joinMappedHexInterfaces(mesh::Mesh& mesh, const std::vector<BodyRange>& ranges,
                             const std::vector<detail::OcctBoxFaceContactOutcome>& contacts,
                             const detail::OcctPadAssembly* turnedPads, NativeCadHexReport& report, Work& work) {
    need(!contacts.empty(), NativeCadMeshReason::UnresolvedBodyInterface);
    const auto nodes = static_cast<std::size_t>(mesh.nodeCount());
    const auto cells = static_cast<std::size_t>(mesh.cellCount());
    constexpr auto bytesPerNode = 2 * sizeof(Index);
    const auto memory = work.o.maximumPrimitiveWorkingBytes;
    need(nodes <= memory / bytesPerNode && cells <= memory - nodes * bytesPerNode,
         NativeCadMeshReason::BudgetExceeded);
    auto remaining = memory - nodes * bytesPerNode - cells;
    need(contacts.size() <= remaining / sizeof(NativeCadHexInterface), NativeCadMeshReason::BudgetExceeded);
    remaining -= contacts.size() * sizeof(NativeCadHexInterface);
    MappedHexJoin join{std::vector<Index>(nodes, kInvalidIndex), std::vector<Index>(nodes, kInvalidIndex),
                       std::vector<bool>(cells)};
    std::vector<NativeCadHexInterface> interfaces;
    interfaces.reserve(contacts.size());
    double area = 0;
    std::uint64_t quads = 0, sharedNodes = 0;
    for (const auto& contact : contacts) {
        const auto patchId = static_cast<Index>(interfaces.size());
        const auto* turnedPad = turnedPads ? &turnedPads->contacts[patchId] : nullptr;
        auto row = matchMappedHexPatch(mesh, ranges, contact, patchId, turnedPad, join, remaining, work);
        area += row.area;
        quads += row.sharedQuads;
        interfaces.push_back(row);
    }
    need(finite(area), NativeCadMeshReason::GeometryError);
    mesh::Mesh joined;
    joined.reserveAppend(static_cast<std::size_t>(nodes), static_cast<std::size_t>(cells),
                         static_cast<std::size_t>(mesh.connectivityCount()));
    for (Index i = 0; i < mesh.nodeCount(); ++i) {
        work.tick();
        if (join.parent[i] != kInvalidIndex && join.parent[i] != i) continue;
        if (join.parent[i] == i) ++sharedNodes;
        join.remap[i] = joined.addNode(mesh.node(i), mesh.nodeClass(i));
    }
    for (Index i = 0; i < mesh.nodeCount(); ++i) {
        work.tick();
        if (join.parent[i] != kInvalidIndex && join.parent[i] != i)
            join.remap[i] = join.remap[join.root(i, work)];
    }
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        work.tick();
        if (join.discard[i]) continue;
        const auto& cell = mesh.cell(i);
        const auto* old = mesh.cellNodes(i);
        const auto width = static_cast<std::size_t>(mesh::nodesPerCell(cell.type));
        std::array<Index, 8> ids{};
        need(width <= ids.size(), NativeCadMeshReason::InternalError);
        for (std::size_t k = 0; k < width; ++k) {
            ids[k] = join.remap[old[k]];
            need(ids[k] != kInvalidIndex, NativeCadMeshReason::InternalError);
        }
        joined.addCell(cell.type, std::span<const Index>(ids.data(), width), cell.onEntity);
    }
    joined.swap(mesh);
    report.interfaceQuads = quads;
    report.interfaceCornerNodes = sharedNodes;
    report.interfaceArea = area;
    if (interfaces.size() == 1) report.interfaceFaceTags = interfaces.front().faceTags;
    report.interfaces = std::move(interfaces);
}

std::uint64_t payload(std::uint64_t nodes,std::uint64_t cells,std::uint64_t connectivity) {
    std::uint64_t total=0;
    for(const auto [count,width]:{std::pair{nodes,std::uint64_t(sizeof(Vec3)+sizeof(mesh::Classification))},
                                 std::pair{cells,std::uint64_t(sizeof(mesh::Cell))},std::pair{connectivity,std::uint64_t(sizeof(Index))}}) {
        need(count<=(UINT64_MAX-total)/width,NativeCadMeshReason::BudgetExceeded);total+=count*width;
    }
    return total;
}
using MappedContactCuts = std::array<std::vector<double>, 3>;

// A split on one side of a shared face must reach its neighbor. Collect the
// certified patch limits once and apply every interior cut on each body's
// tensor grid. A cut from a second pad can then cross the first pad's footprint.
MappedContactCuts mappedContactCuts(const std::vector<detail::OcctBoxFaceContactOutcome>& contacts, Work& work) {
    need(contacts.size() <= work.o.maximumPrimitiveWorkingBytes / (6 * sizeof(double)),
         NativeCadMeshReason::BudgetExceeded);
    MappedContactCuts cuts;
    for (int axis = 0; axis < 3; ++axis) {
        auto& positions = cuts[axis];
        positions.reserve(2 * contacts.size());
        for (const auto& contact : contacts) {
            work.tick();
            positions.push_back(coord(contact.footprint.lower, axis));
            positions.push_back(coord(contact.footprint.upper, axis));
        }
        std::sort(positions.begin(), positions.end(), [&](double a, double b) {
            work.tick();
            return a < b;
        });
        positions.erase(std::unique(positions.begin(), positions.end()), positions.end());
    }
    return cuts;
}

std::uint32_t boxDivisions(double span, double target, double frameRoundoff) {
    const double ratio = span / target, nearest = std::round(ratio);
    // Reprojecting CAD corners can put a segment just above an exact multiple
    // of the target. Preserve its integer count under a rigid rotation.
    const double count = frameRoundoff > 0 && nearest >= 1 &&
        std::abs(span - nearest * target) <= frameRoundoff ? nearest : std::ceil(ratio);
    need(count >= 1 && count <= 1'000'000, NativeCadMeshReason::BudgetExceeded);
    return static_cast<std::uint32_t>(count);
}

std::vector<double> imprintedAxis(double lo, double hi, const std::vector<double>& cuts,
                                  double target, double frameRoundoff, std::uint64_t maxPoints, Work& work) {
    const auto first = std::upper_bound(cuts.begin(), cuts.end(), lo);
    const auto end = std::lower_bound(first, cuts.end(), hi);
    const auto intervals = [&](auto visit) {
        double start = lo;
        for (auto cut = first; ; ++cut) {
            const double stop = cut == end ? hi : *cut;
            visit(start, stop, boxDivisions(stop - start, target, frameRoundoff));
            if (cut == end) break;
            start = stop;
        }
    };
    std::uint64_t points = 1;
    intervals([&](double, double, std::uint32_t n) {
        points += n;
        need(points <= maxPoints && points <= 1'000'001, NativeCadMeshReason::BudgetExceeded);
    });
    work.tick(points);
    std::vector<double> axis;
    axis.reserve(points);
    axis.push_back(lo);
    intervals([&](double a, double b, std::uint32_t n) {
        for (std::uint32_t j = 1; j <= n; ++j) {
            const double x = j == n ? b : std::lerp(a, b, static_cast<double>(j) / n);
            need(x > axis.back(), NativeCadMeshReason::GeometryError);
            axis.push_back(x);
        }
    });
    return axis;
}

struct BoxMapping {
    // Signed frame-axis numbers for the mapped control's U, V and W.
    std::array<int, 3> directions;
    int sourceFace, targetFace;
};

BoxMapping boxMapping(const detail::OcctBoxGridSource& source, const OcctModel& model) {
    // GeometryMesher selects the lowest-tag source face on a certified box,
    // follows its original CAD wire, and takes W toward the opposite face.
    const auto& sides = source.block.boundaryClassifications;
    const auto selected = std::min_element(sides.begin(), sides.end(), [](auto a, auto b) { return a.tag < b.tag; });
    const auto loops = model.face(selected->tag)->boundaryLoops();
    need(loops.size() == 1 && loops[0].size() == 4, NativeCadMeshReason::InternalError);
    const auto& edges = loops.front();
    const auto* first = model.edge(edges[0]);
    const auto* next = model.edge(edges[1]);
    const auto* last = model.edge(edges[3]);
    const int end = first->endVertexTag();
    const bool forward = end == next->startVertexTag() || end == next->endVertexTag();
    const int p0 = forward ? first->startVertexTag() : end;
    const int p1 = forward ? end : first->startVertexTag();
    const int p3 = p0 == last->startVertexTag() ? last->endVertexTag() : last->startVertexTag();
    const auto& hex = topo::traits(topo::ElementType::Hex8);
    const auto corner = [&](int tag) {
        for (unsigned i = 0; i < hex.cornerCount; ++i) {
            if (source.block.vertexClassifications[i].tag == tag) {
                const auto p = hex.refCoords[i];
                return Vec3{p.x, p.y, p.z};
            }
        }
        throw Stop{NativeCadMeshReason::InternalError};
    };
    auto u = corner(p1) - corner(p0), v = corner(p3) - corner(p0);
    constexpr std::array<int,6> signedW{3,-3,2,-1,-2,1}; // -Z,+Z,-Y,+X,+Y,-X faces
    constexpr std::array<int,6> opposite{1,0,4,5,2,3};
    const auto side = static_cast<std::size_t>(selected - sides.begin());
    const int w = signedW[side];
    if (coord(u.cross(v), std::abs(w)-1) * w < 0) std::swap(u, v);
    const auto signedAxis = [](Vec3 d) {
        for (int i = 0; i < 3; ++i)
            if (coord(d, i) != 0) return coord(d, i) > 0 ? i+1 : -i-1;
        throw Stop{NativeCadMeshReason::InternalError};
    };
    return {{signedAxis(u), signedAxis(v), w}, selected->tag, sides[opposite[side]].tag};
}

std::vector<double> mappedBoxAxis(double lo, double hi, double frameRoundoff, unsigned logical,
                                  bool reversed, std::uint64_t maxPoints, Work& work) {
    const auto& controls = *work.o.hex;
    auto count = controls.divisions[logical];
    if (!count) count = boxDivisions(hi - lo, work.o.geometry.targetSize, frameRoundoff);
    if (logical == 2 && count == 1)
        need(controls.endToStartRatios[logical] == 1, NativeCadMeshReason::UnsupportedControl);
    need(static_cast<std::uint64_t>(count) + 1 <= maxPoints, NativeCadMeshReason::BudgetExceeded);
    work.tick(static_cast<std::uint64_t>(count) + 1);
    double ratio = controls.endToStartRatios[logical];
    if (reversed) ratio = 1. / ratio;
    auto distribution = algo::buildStructuredAxisDistribution(count,
        {algo::StructuredAxisGrowthMode::EndToStartCellWidthRatio, ratio, controls.maximumAdjacentRatio});
    need(distribution.reason != algo::StructuredGrowthReason::AllocationFailed, NativeCadMeshReason::AllocationFailed);
    need(distribution.valid, NativeCadMeshReason::UnsupportedControl);
    for (auto& station : distribution.boundaries) station = std::lerp(lo, hi, station);
    return std::move(distribution.boundaries);
}

std::array<std::uint32_t, 3> meshImprintedBox(const detail::OcctBoxGridSource& source,
                                              const MappedContactCuts& cuts, const std::optional<BoxMapping>& mapping,
                                              mesh::Mesh& body, Work& work) {
    const auto& limits = work.o.geometry;
    const auto cutBytes = (cuts[0].capacity() + cuts[1].capacity() + cuts[2].capacity()) * sizeof(double);
    need(cutBytes <= work.o.maximumPrimitiveWorkingBytes, NativeCadMeshReason::BudgetExceeded);
    const auto memory = work.o.maximumPrimitiveWorkingBytes - cutBytes;
    const auto pointLimit = std::min({limits.maximumNodes, limits.maximumMeshingWork, memory / (3 * sizeof(double))});
    std::array<std::vector<double>, 3> axes;
    std::array<std::uint32_t, 3> divisions{};
    for (int logical = 0; logical < 3; ++logical) {
        const int direction = mapping ? mapping->directions[logical] : logical + 1;
        const int axis = std::abs(direction) - 1;
        const auto lo = coord(source.lower, axis), hi = coord(source.upper, axis);
        axes[axis] = mapping ? mappedBoxAxis(lo, hi, source.frame.roundoff, logical, direction < 0, pointLimit, work) :
            imprintedAxis(lo, hi, cuts[axis], limits.targetSize, source.frame.roundoff, pointLimit, work);
        divisions[logical] = static_cast<std::uint32_t>(axes[axis].size() - 1);
    }
    const std::uint64_t nx = axes[0].size()-1, ny = axes[1].size()-1, nz = axes[2].size()-1;
    // Each axis is capped at one million cells before these products.
    const auto nodes = (nx+1)*(ny+1)*(nz+1), hexes = nx*ny*nz;
    const auto quads = 2*(nx*ny + nx*nz + ny*nz), cells = hexes + quads;
    const auto connectivity = 8*hexes + 4*quads;
    const auto axisBytes = (nx + ny + nz + 3) * sizeof(double);
    const auto bytes = payload(nodes, cells, connectivity);
    need(nodes <= limits.maximumNodes && cells <= limits.maximumCells && bytes <= limits.maximumOutputBytes &&
         nodes + cells <= limits.maximumMeshingWork && bytes <= memory - axisBytes,
         NativeCadMeshReason::BudgetExceeded);
    work.tick(nodes + cells);
    auto grid = source.block;
    grid.cellsU = static_cast<std::uint32_t>(nx);
    grid.cellsV = static_cast<std::uint32_t>(ny);
    grid.cellsW = static_cast<std::uint32_t>(nz);
    body.reserveAppend(nodes, cells, connectivity);
    for (std::uint32_t k = 0; k <= nz; ++k) {
        work.tick();
        for (std::uint32_t j = 0; j <= ny; ++j)
            for (std::uint32_t i = 0; i <= nx; ++i)
                body.addNode(source.frame.toWorld({axes[0][i], axes[1][j], axes[2][k]}),
                             algo::structuredBlockNodeClassification(grid, i, j, k));
    }
    const auto& hex = topo::traits(topo::ElementType::Hex8);
    for (std::uint32_t k = 0; k < nz; ++k) {
        work.tick();
        for (std::uint32_t j = 0; j < ny; ++j) {
            for (std::uint32_t i = 0; i < nx; ++i) {
                std::array<Index, 8> ids;
                for (unsigned c = 0; c < ids.size(); ++c) {
                    const auto p = hex.refCoords[c];
                    ids[c] = static_cast<Index>(((k + (p.z > 0)) * (ny+1) + j + (p.y > 0)) *
                                                (nx+1) + i + (p.x > 0));
                }
                body.addCell(mesh::CellType::Hex8, ids, grid.volumeClassification);
                const std::array boundary{k == 0, k+1 == nz, j == 0, i+1 == nx, j+1 == ny, i == 0};
                for (unsigned f = 0; f < boundary.size(); ++f) {
                    if (!boundary[f]) continue;
                    const auto& corners = hex.faces[f].v;
                    const std::array quad{ids[corners[0]], ids[corners[1]], ids[corners[2]], ids[corners[3]]};
                    body.addCell(mesh::CellType::Quad4, quad, grid.boundaryClassifications[f]);
                }
            }
        }
    }
    return divisions;
}

int faceRole(const Recognition& r,int tag) {
    auto f=r.faces.find(tag); need(f!=r.faces.end()&&f->second>0,NativeCadMeshReason::RecognitionFailed); return f->second;
}
mesh::Classification classify(const OcctModel& m,const View& v,const Recognition& r,
                               Vec3 p,mesh::Classification c, Work& work,double& error,bool nativeSurface,
                               bool tryFaceWitness) {
    if(c.dim==3) return {3,v.body->tag()};
    if(!r.analytic||nativeSurface) {
        work.tick(); Vec3 q;
        const auto tolerance=std::max(8*m.tolerance(c.dim,c.tag),1e-9);
        if(c.dim==0) {const auto* vertex=m.vertex(c.tag);need(vertex!=nullptr,NativeCadMeshReason::GeometryError);q=vertex->position();}
        else if(c.dim==1) {const auto* edge=m.edge(c.tag);need(edge!=nullptr,NativeCadMeshReason::GeometryError);q=edge->closestPoint(p);}
        else {
            Vec2 uv;
            const auto* face=m.face(c.tag);
            need(c.dim==2&&face,NativeCadMeshReason::GeometryError);
            const bool witness=tryFaceWitness&&face->projectPoint(p,uv,q)&&(p-q).norm()<=tolerance;
            need(witness||(nativeSurface?closestPointOnOcctFace(m,c.tag,p,q):face->projectPoint(p,uv,q)),
                 NativeCadMeshReason::GeometryError);
        }
        const double e=(p-q).norm();error=std::max(error,e);
        need(finite(e)&&e<=tolerance,NativeCadMeshReason::GeometryError);return c;
    }
    // Resolve supported primitive boundary features against this body's actual
    // CAD incidence. This changes classifications only; no nodes are merged.
    if(c.dim<=2) {
        for(auto vert:v.vs) { work.tick();
            const double e=(vert->position()-p).norm();
            if(e<=std::max(m.tolerance(0,vert->tag()),1e-10)) {error=std::max(error,e);return {0,vert->tag()};}
        }
        for(auto edge:v.es) { work.tick();
            const double e=(edge->closestPoint(p)-p).norm();
            if(e<=std::max(m.tolerance(1,edge->tag()),1e-10)) {error=std::max(error,e);return {1,edge->tag()};}
        }
        if(c.dim<=1)need(false,NativeCadMeshReason::GeometryError);
    }
    const int tag=faceRole(r,c.tag); const auto* f=m.face(tag);
    Vec2 uv; Vec3 q; work.tick(); need(f->projectPoint(p,uv,q),NativeCadMeshReason::GeometryError);
    const double e=(p-q).norm(); error=std::max(error,e);
    need(e<=std::max(m.tolerance(2,tag)*8,1e-9),NativeCadMeshReason::GeometryError);
    return {2,tag};
}
void append(const OcctModel& m,const View& view,const Recognition& r,const mesh::Mesh& body,
            mesh::Mesh& all,NativeCadBodyMeshReport& report,Work& work,bool nativeSurface=false,
            bool originalFacetCentersCertified=false,bool useTrimmedClosestPointForFacets=false) {
    const auto& o=work.o.geometry;
    const auto n=static_cast<std::uint64_t>(all.nodeCount())+body.nodeCount();
    const auto c=static_cast<std::uint64_t>(all.cellCount())+body.cellCount();
    const auto cn=static_cast<std::uint64_t>(all.connectivityCount())+body.connectivityCount();
    need(n<=o.maximumNodes&&c<=o.maximumCells&&payload(n,c,cn)<=o.maximumOutputBytes,
         NativeCadMeshReason::BudgetExceeded);
    all.reserveAppend(body.nodeCount(),body.cellCount(),body.connectivityCount());
    const Index offset=all.nodeCount();
    const std::string_view route(report.route);
    const bool tryFaceWitness=route=="native_frontal_surface"||route=="native_frontal_quality"||
        route=="native_curvature_surface"||route=="native_spatial_sizing";
    const auto chord=std::max(report.surfaceChordErrorLimit*1.01,1e-7);
    detail::OcctStageTrace phase("assembly_boundary_node_checks",view.body->tag());
    for(Index i=0;i<body.nodeCount();++i) all.addNode(body.node(i),
        classify(m,view,r,body.node(i),body.nodeClass(i),work,report.maximumBoundaryNodeError,nativeSurface,tryFaceWitness));
    phase.next("assembly_cell_copy_and_facet_checks");
    std::array<Index,10> ids{};
    for(Index i=0;i<body.cellCount();++i) {
        work.tick(); const auto& cell=body.cell(i); const auto* nodes=body.cellNodes(i);
        auto cls=cell.onEntity;
        if(r.analytic&&!nativeSurface) cls=cls.dim==3?mesh::Classification{3,view.body->tag()}:mesh::Classification{2,faceRole(r,cls.tag)};
        const int width=mesh::nodesPerCell(cell.type);
        for(int j=0;j<width;++j) ids[j]=nodes[j]+offset;
        all.addCell(cell.type,std::span<const Index>(ids.data(),width),cls);
        if(cls.dim==2&&!originalFacetCentersCertified) {
            Vec3 center{}; for(int j=0;j<width;++j)center=center+body.node(nodes[j]); center=center/static_cast<double>(width);
            Vec2 uv;Vec3 projected;work.tick();
            // A point on the trimmed face is a direct upper bound for the
            // distance. Preserve the full shape-distance query when it misses.
            const bool witness=tryFaceWitness&&m.face(cls.tag)->projectPoint(center,uv,projected)&&
                (center-projected).norm()<=chord;
            need(witness||((nativeSurface||useTrimmedClosestPointForFacets)?
                closestPointOnOcctFace(m,cls.tag,center,projected):
                m.face(cls.tag)->projectPoint(center,uv,projected)),NativeCadMeshReason::GeometryError);
            report.maximumBoundarySampleError=std::max(report.maximumBoundarySampleError,(center-projected).norm());
        }
    }
}
bool nativeStarFallback(const OcctModel& model,const View& view,const NativeCadMeshOptions& options,
                        mesh::Mesh& body,NativeCadBodyMeshReport& report,Work& work) {
    const auto& o=options.geometry;Vec3 lo,hi;view.body->bbox(lo,hi);const double diagonal=(hi-lo).norm();
    need(o.maximumMeshingWork>0&&o.maximumNodes>=5&&o.maximumCells>=8&&payload(5,8,28)<=o.maximumOutputBytes,NativeCadMeshReason::BudgetExceeded);
    const double chord=options.maximumChordError>0?options.maximumChordError:
        std::min(o.targetSize*.05,diagonal*.0025);
    need(chord>0&&finite(chord),NativeCadMeshReason::InvalidRequest);
    report.route="native_surface_star";report.surfaceChordErrorLimit=chord;
    report.sourceShell={};report.sourceShell.requestedGlobalSize=o.targetSize;
    report.sourceShell.requestedChordError=options.maximumChordError;
    report.sourceShell.maximumRelativeVolumeError=options.maximumRelativeVolumeError;
    report.sourceShell.nativeFallbackRequested=options.allowNativeSourceFallback;
    if(options.allowNativeSourceFallback)
        report.sourceShell.nativeFallbackDiagnostic="requires_single_body_live_constructor";
    double deflection=chord*.4;
    for(unsigned attempt=0;attempt<3;++attempt) {
        work.tick();++report.surfaceAttempts;report.surfaceDeflection=deflection;
        auto& sourceAttempt=report.sourceShell.attempts[report.sourceShell.count++];
        sourceAttempt.chordErrorLimit=chord;
        sourceAttempt.provider="native_tessellation";
        OcctBoundaryOptions bo;bo.linearDeflection=deflection;bo.maximumChordError=chord;
        sourceAttempt.angularDeflection=bo.angularDeflection;
        bo.maximumNodes=o.maximumNodes;bo.maximumTriangles=o.maximumCells/2;
        bo.maximumOutputBytes=o.maximumOutputBytes;
        bo.maximumWork=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
        bo.cancellation=o.cancellation;mesh::Mesh boundary;
        const auto surfaceStarted=Clock::now();
        detail::OcctStageTrace phase("surface",view.body->tag());
        OcctBoundaryOutcome surface;
        std::unique_ptr<detail::OcctBoundarySession> candidateSession;
        if(options.deferDiscardedNativeFacetChecks) {
            OcctBoundaryOutcome preparation;
            candidateSession=detail::OcctBoundarySession::prepare(model,bo,preparation,
                detail::OcctBoundaryAuditPolicy::PerBoundary,detail::OcctBoundaryFacetPolicy::DeferredCandidate);
            if(candidateSession){surface=candidateSession->boundary(view.body->tag(),boundary);surface.work+=preparation.work;}
            else surface=std::move(preparation);
        } else surface=buildOcctBoundary(model,view.body->tag(),bo,boundary);
        phase.finish(occtBoundaryReasonName(surface.reason));
        report.nativeSurfaceSeconds+=elapsed(surfaceStarted);
        report.nativeSurfaceReason=occtBoundaryReasonName(surface.reason);report.nativeSurfaceWork+=surface.work;
        sourceAttempt.seconds=elapsed(surfaceStarted);sourceAttempt.work=surface.work;
        sourceAttempt.nodes=surface.nodes;sourceAttempt.triangles=surface.triangles;
        sourceAttempt.published=surface.published;sourceAttempt.sourceModelUnmodified=surface.sourceModelUnmodified;
        sourceAttempt.surfaceDiagnostic=report.nativeSurfaceReason;
        sourceAttempt.signedVolume=surface.signedSurfaceVolume;sourceAttempt.cadVolume=surface.cadVolume;
        sourceAttempt.relativeVolumeError=surface.relativeVolumeError;
        sourceAttempt.volumeCriterionMet=surface.published&&surface.relativeVolumeError<=options.maximumRelativeVolumeError;
        report.sourceShell.diagnostic=surface.published?"volume_criterion_met":report.nativeSurfaceReason;
        report.surfaceTriangles=surface.triangles;work.tick(surface.work);
        report.maximumBoundarySampleError=surface.maximumFacetSampleError;
        report.maximumBoundaryNodeError=surface.maximumNodeProjectionError;
        if(!surface.published) {
            if(surface.reason==OcctBoundaryReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
            if(surface.reason==OcctBoundaryReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
            if(surface.reason==OcctBoundaryReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
            if(surface.reason==OcctBoundaryReason::SourceChanged)throw Stop{NativeCadMeshReason::InternalError};
            if(surface.reason==OcctBoundaryReason::GeometryError&&attempt<2){deflection*=.5;continue;}
            return false;
        }
        if(surface.relativeVolumeError>options.maximumRelativeVolumeError){
            report.sourceShell.diagnostic="native-boundary-volume-error";
            if(attempt<2){deflection*=.5;continue;}
            report.nativeVolumeReason="native-boundary-volume-error";return false;
        }
        detail::OcctStarOptions so;
        const auto remaining=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
        need(remaining>0,NativeCadMeshReason::BudgetExceeded);
        // A unsuccessful kernel search must leave work for another strategy.
        so.maximumWork=options.useNativePartitionFallback?
            std::min(remaining,std::max<std::uint64_t>(20000,o.maximumMeshingWork/5)):remaining;
        so.maximumBoundaryNodes=o.maximumNodes;so.maximumBoundaryTriangles=bo.maximumTriangles;
        so.maximumProposalSweeps=16;so.maximumNodes=o.maximumNodes;so.maximumCells=o.maximumCells;
        so.maximumOutputBytes=o.maximumOutputBytes;so.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
        so.auditLimits.maximumTemporaryBytes=o.maximumAuditTemporaryBytes;so.auditLimits.maximumFaceUses=o.maximumAuditFaceUses;
        so.cancellation=o.cancellation;
        const auto volumeStarted=Clock::now();
        phase.next("volume_fill");
        const auto volume=detail::buildOcctStarVolume(boundary,view.body->tag(),so,body);
        phase.finish(volume.diagnostic);
        report.nativeVolumeSeconds+=elapsed(volumeStarted);
        report.nativeVolumeReason=volume.diagnostic;report.nativeVolumeWork+=volume.workUsed;
        report.exactSurfacePairs=volume.exactBoundaryPairs;report.kernelTrials=volume.kernelTrials;work.tick(volume.workUsed);
        if(volume.reason==detail::OcctStarReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
        if(volume.reason==detail::OcctStarReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
        if(volume.reason==detail::OcctStarReason::WorkBudget&&options.useNativePartitionFallback&&
           std::string_view(volume.diagnostic)=="work-budget"&&work.count<options.maximumValidationWork)return false;
        if(volume.reason==detail::OcctStarReason::WorkBudget||volume.reason==detail::OcctStarReason::OutputBudget)throw Stop{NativeCadMeshReason::BudgetExceeded};
        if(!volume.published)return false;
        phase.next("cad_validation");
        work.tick();bool inside=view.body->isInside(volume.kernel);
        for(Index i=0;inside&&i<body.cellCount();++i){work.tick();const auto& c=body.cell(i);
            if(c.type!=mesh::CellType::Tet4)continue;
            const auto ns=body.cellNodes(i);Vec3 center{};
            for(unsigned j=0;j<4;++j)center=center+body.node(ns[j]);
            inside=view.body->isInside(center/4.0);
        }
        if(!inside){report.nativeVolumeReason="native_tet_centroid_outside";
            if(attempt<2){deflection*=.5;continue;}return false;}
        if(options.deferDiscardedNativeFacetChecks) {
            bo.maximumWork=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
            const auto snapshotLimit=std::min<std::uint64_t>(64ULL*1024*1024,options.maximumPrimitiveWorkingBytes/8);
            need(bo.maximumWork&&snapshotLimit,NativeCadMeshReason::BudgetExceeded);
            const auto auditStarted=Clock::now();
            const auto audit=detail::auditOcctBoundaryFacets(model,view.body->tag(),boundary,bo,
                snapshotLimit);
            report.nativeSurfaceSeconds+=elapsed(auditStarted);
            report.nativeSurfaceWork+=audit.work;work.tick(audit.work);
            report.nativeSurfaceReason=occtBoundaryReasonName(audit.reason);
            report.maximumBoundarySampleError=audit.maximumFacetSampleError;
            if(!audit.completed) {
                if(audit.reason==OcctBoundaryReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                if(audit.reason==OcctBoundaryReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                if(audit.reason==OcctBoundaryReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
                if(audit.reason==OcctBoundaryReason::SourceChanged||audit.reason==OcctBoundaryReason::InternalError)
                    throw Stop{NativeCadMeshReason::InternalError};
                if(audit.reason==OcctBoundaryReason::GeometryError&&attempt<2){deflection*=.5;continue;}
                return false;
            }
            need(audit.sourceModelUnmodified&&audit.samples==4*boundary.cellCount(),NativeCadMeshReason::InternalError);
            // Compare with the original snapshot taken before copying, across
            // all volume feasibility/classification and deferred facet calls.
            const auto finalSourceStarted=Clock::now();
            const auto sourceAudit=candidateSession->auditSource(options.maximumValidationWork-work.count);
            report.nativeSurfaceSeconds+=elapsed(finalSourceStarted);
            report.nativeSurfaceWork+=sourceAudit.work;work.tick(sourceAudit.work);
            if(sourceAudit.reason==OcctBoundaryReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
            if(sourceAudit.reason==OcctBoundaryReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
            if(sourceAudit.reason==OcctBoundaryReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
            need(sourceAudit.reason==OcctBoundaryReason::None&&sourceAudit.sourceModelUnmodified,NativeCadMeshReason::InternalError);
        }
        report.route="native_surface_star";report.meshVolume=volume.boundaryVolume;report.boundaryEmbeddingCertified=volume.embedded;
        report.sourceShell.accepted=true;report.sourceShell.diagnostic="accepted";
        report.volumeSizingApplied=false;report.volumeSizingDiagnostic="kernel_fan_has_no_volume_size_field";return true;
    }
    return false;
}
bool nativeContactCylinder(const OcctModel& model,const View& view,const mesh::Mesh& accepted,
                           const NativeCadMeshOptions& options,mesh::Mesh& body,
                           NativeCadBodyMeshReport& report,Work& work) {
    using namespace detail;const auto& o=options.geometry;
    Vec3 lo,hi;view.body->bbox(lo,hi);
    const double chord=options.maximumChordError>0?options.maximumChordError:
        std::min(o.targetSize*.05,(hi-lo).norm()*.0025);
    OcctContactCylinderOptions co;co.maximumChordError=chord;
    co.maximumRelativeVolumeError=options.maximumRelativeVolumeError;
    co.maximumWork=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
    need(co.maximumWork>0,NativeCadMeshReason::BudgetExceeded);
    co.maximumNodes=o.maximumNodes;co.maximumCells=o.maximumCells;
    co.maximumOutputBytes=o.maximumOutputBytes;co.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
    co.maximumSnapshotBytes=std::min<std::uint64_t>(64ULL*1024*1024,options.maximumPrimitiveWorkingBytes/8);
    co.cancellation=o.cancellation;
    co.star.maximumWork=co.maximumWork;co.star.maximumProposalSweeps=16;
    co.star.maximumBoundaryNodes=o.maximumNodes;co.star.maximumBoundaryTriangles=o.maximumCells/2;
    co.star.maximumNodes=o.maximumNodes;co.star.maximumCells=o.maximumCells;
    co.star.maximumOutputBytes=o.maximumOutputBytes;co.star.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
    co.star.auditLimits.maximumTemporaryBytes=o.maximumAuditTemporaryBytes;
    co.star.auditLimits.maximumFaceUses=o.maximumAuditFaceUses;co.star.auditLimits.cancellation=o.cancellation;
    const auto result=buildOcctContactCylinder(model,view.body->tag(),accepted,co,body);
    work.tick(result.workUsed);report.contactCylinderReason=occtContactCylinderReasonName(result.reason);
    report.contactSourceEdgeTag=result.sourceEdgeTag;report.contactTargetEdgeTag=result.targetEdgeTag;
    report.contactRingNodes=result.ringNodes;report.contactCylinderWork=result.workUsed;
    if(result.reason==OcctContactCylinderReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
    if(result.reason==OcctContactCylinderReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
    if(result.reason==OcctContactCylinderReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
    if(result.reason==OcctContactCylinderReason::SourceChanged||result.reason==OcctContactCylinderReason::InternalError)
        throw Stop{NativeCadMeshReason::InternalError};
    if(!result.published)return false;
    report.route="native_contact_cylinder";report.meshVolume=result.meshVolume;
    report.maximumBoundaryNodeError=result.maximumBoundaryNodeError;
    report.maximumBoundarySampleError=result.maximumBoundarySampleError;
    report.surfaceChordErrorLimit=chord;report.boundaryEmbeddingCertified=true;
    for(Index i=0;i<body.cellCount();++i){work.tick();if(body.cell(i).type==mesh::CellType::Tri3)++report.surfaceTriangles;}
    return true;
}
bool hasSplineRichBoundary(const OcctModel& model,const View& view) {
    unsigned splineFaces=0;
    for(const auto* face:view.fs){
        const auto kind=BRepAdaptor_Surface(detail::OcctModelAccess::face(model,face->tag()),false).GetType();
        if((kind==GeomAbs_BSplineSurface||kind==GeomAbs_BezierSurface)&&++splineFaces>=4)return true;
    }
    return false;
}
enum class NativePartitionPass {Full,Midplanes,ChordTrial};
bool nativePartitionFallback(const OcctModel& model,const View& view,const NativeCadMeshOptions& options,
                             mesh::Mesh& body,NativeCadBodyMeshReport& report,Work& work,
                             NativePartitionPass pass=NativePartitionPass::Full,bool preferFixedGrid=false) {
    using namespace detail;const auto& o=options.geometry;
    need(options.maximumNativePartitionPieces>0&&o.maximumMeshingWork>0,NativeCadMeshReason::BudgetExceeded);
    enum class Priority {Normal,ChordGrid,CoarseGrid,FixedGrid,FixedGridRepair,Concave};
    struct Attempt {OcctPartitionPolicy policy;unsigned density;const char* name;
        unsigned kernelSweeps=16;std::uint64_t pieceWork=200000;unsigned refinements=3;
        double deflectionFraction=1;bool containmentOnly=false;bool recoverPlc=false;
        bool featureRecovery=false,liveRecovery=false;Priority priority=Priority::Normal;};
    const std::array attempts{
        Attempt{OcctPartitionPolicy::CartesianMidplanes,2,"cartesian_midplanes"},
        Attempt{OcctPartitionPolicy::CartesianGrid,5,"cartesian_fifths_chord_trial",
                16,200000,1,1,false,false,false,false,Priority::ChordGrid},
        Attempt{OcctPartitionPolicy::CartesianGrid,3,"cartesian_thirds_local_recovery",
                16,1'000'000,1,1,false,false,false,true},
        Attempt{OcctPartitionPolicy::CartesianGrid,3,"cartesian_thirds_priority",
                16,1'000'000,1,1,false,false,false,true,Priority::CoarseGrid},
        Attempt{OcctPartitionPolicy::CartesianGrid,5,"cartesian_fifths_priority",
                16,200000,1,1,false,false,false,false,Priority::FixedGrid},
        Attempt{OcctPartitionPolicy::CartesianGrid,5,"cartesian_fifths_local_recovery",
                16,1'000'000,1,1,false,false,false,true,Priority::FixedGridRepair},
        Attempt{OcctPartitionPolicy::CoaxialAngular,8,"coaxial_angular"},
        Attempt{OcctPartitionPolicy::NativeFeatureAxes,4,"native_feature_axes_4"},
        Attempt{OcctPartitionPolicy::NativeFeatureAxes,4,"native_feature_axes_4_extended",256,500000},
        Attempt{OcctPartitionPolicy::NativeCircularFeatureAxes,4,"native_circular_feature_axes_4",256,500000,3,.007,true},
        Attempt{OcctPartitionPolicy::NativeCircularFeatureAxes,2,"native_circular_feature_axes_2",256,500000,3,.007,true},
        Attempt{OcctPartitionPolicy::NativeFeatureAxes,8,"native_feature_axes_8"},
        Attempt{OcctPartitionPolicy::NativeConcaveFeatureAxes,8,"native_concave_feature_axes_8_priority",
                256,500000,3,.2,false,false,false,false,Priority::Concave},
        Attempt{OcctPartitionPolicy::NativeCircularFeatureAxes,4,"native_circular_feature_axes_4",256,500000,3,.007},
        Attempt{OcctPartitionPolicy::NativeCircularFeatureAxes,2,"native_circular_feature_axes_2",256,500000,3,.007},
        Attempt{OcctPartitionPolicy::NativeFeatureAxes,2,"native_feature_axes_2"},
        Attempt{OcctPartitionPolicy::CartesianGrid,3,"cartesian_thirds"},
        Attempt{OcctPartitionPolicy::CartesianGrid,5,"cartesian_fifths"},
        Attempt{OcctPartitionPolicy::NativeConcaveFeatureAxes,8,"native_concave_feature_axes_8",256,500000,3,.2},
        Attempt{OcctPartitionPolicy::NativeConcaveFeatureAxes,16,"native_concave_feature_axes_16",256,500000,3,.2},
        Attempt{OcctPartitionPolicy::NativePrincipalFeatureAxes,8,"native_principal_feature_axes_8_fine",256,5000000,3,1./800},
        Attempt{OcctPartitionPolicy::NativeConcaveFeatureAxes,16,"native_concave_feature_axes_16_plc_recovery",256,1000000,3,.2,false,true},
        // Keep established successful policies ahead of these construction
        // attempts. Adaptive surface recovery can be expensive even when a
        // later established policy already produces the accepted mesh.
        Attempt{OcctPartitionPolicy::NativePrincipalFeatureAxes,4,"native_principal_feature_axes_4_surface_recovery",256,1000000,1,.4,false,false,true},
        Attempt{OcctPartitionPolicy::NativeConcaveFeatureAxes,8,"native_concave_feature_axes_8_surface_recovery",256,1000000,1,.4,false,false,true}};
    bool admissionRefused=false,extendedKernelRequired=false,circularContainmentRequired=false;
    unsigned circularPoliciesTried=0;double featureDeflection=0;
    std::vector<OcctPartitionPlane> retainedRecoveryPlanes;
    double retainedRecoveryDeflection=0;
    const auto reported=[&](std::string_view policy,std::string_view diagnostic){
        return std::ranges::any_of(report.partitionAttemptReports,[&](const auto& prior){
            return prior.policy==policy&&prior.diagnostic==diagnostic;
        });
    };
    bool triedPriorityConcave=false;
    const bool initialCartesianOnly=pass==NativePartitionPass::Midplanes;
    const bool chordTrial=pass==NativePartitionPass::ChordTrial;
    for(const auto& attempt:attempts){const auto policy=attempt.policy;
      if(initialCartesianOnly&&policy!=OcctPartitionPolicy::CartesianMidplanes)break;
      if(chordTrial!=(attempt.priority==Priority::ChordGrid))continue;
      if((attempt.priority==Priority::CoarseGrid||attempt.priority==Priority::FixedGrid)&&!preferFixedGrid)continue;
      if(attempt.priority==Priority::FixedGridRepair&&
         (!preferFixedGrid||!(reported("cartesian_fifths_priority","native-tet-centroid-outside")||
            reported("cartesian_fifths_priority","no-strict-star-kernel-found")||
            reported("cartesian_fifths_priority","boundary-genus-not-zero"))))continue;
      if(attempt.priority==Priority::Concave){
          if(!options.useAdaptiveTetRecovery||o.minimumElementQuality>0||
             !reported("cartesian_midplanes","work-budget")||
             !reported("native_feature_axes_4","partition-budget")||
             !reported("native_feature_axes_8","partition-budget"))continue;
          triedPriorityConcave=true;
      }else if(triedPriorityConcave&&policy==OcctPartitionPolicy::NativeConcaveFeatureAxes&&
               attempt.density==8&&!attempt.featureRecovery)continue;
      if(attempt.liveRecovery&&attempt.priority==Priority::Normal&&
         (!options.useLocalPartitionRecovery||o.minimumElementQuality>0||
         report.partitionAttemptReports.empty()||
         std::string_view(report.partitionAttemptReports.back().diagnostic)!="boundary-genus-not-zero"))continue;
      if(!initialCartesianOnly&&policy==OcctPartitionPolicy::CartesianMidplanes&&
         std::any_of(report.partitionAttemptReports.begin(),report.partitionAttemptReports.end(),
                     [](const auto& r){return std::string_view(r.policy)=="cartesian_midplanes";}))continue;
      // Fine native principal supports are an appended explicit-admission
      // route. Every previously accepted policy keeps its order and result.
      if(policy==OcctPartitionPolicy::NativePrincipalFeatureAxes&&!options.useNativeKernelAdmission)continue;
      if(attempt.featureRecovery&&!options.useNativeKernelAdmission)continue;
      if(attempt.recoverPlc&&!options.useNativeKernelAdmission)continue;
      const bool extended=policy==OcctPartitionPolicy::NativeFeatureAxes&&attempt.kernelSweeps>16;
      if(extended&&!extendedKernelRequired)continue;
      if(policy==OcctPartitionPolicy::NativeCircularFeatureAxes){
          if(attempt.containmentOnly&&!circularContainmentRequired)continue;
          const unsigned bit=attempt.density==4?1:2;
          if(circularPoliciesTried&bit)continue;
          circularPoliciesTried|=bit;
      }
      // Coarse facets can cut across curved material even when the native
      // partition is valid. Retry only failed geometric/surface gates, keeping
      // every earlier attempt charged to the same cumulative work admission.
      double deflection=std::min(report.surfaceDeflection,report.surfaceChordErrorLimit*attempt.deflectionFraction);
      if(chordTrial)deflection=report.surfaceChordErrorLimit;
      if(attempt.featureRecovery)deflection=report.surfaceChordErrorLimit*attempt.deflectionFraction;
      if(extended&&featureDeflection>0)deflection=featureDeflection;
      if(attempt.recoverPlc&&!retainedRecoveryPlanes.empty())deflection=retainedRecoveryDeflection;
      for(unsigned refinement=0;refinement<attempt.refinements;++refinement){
        work.tick();++report.partitionAttempts;
        OcctPartitionMeshOptions po;po.partition.policy=policy;
        po.maximumNativeValidationThreads=options.maximumNativeValidationThreads;
        po.partition.cartesianDivisions=attempt.density;po.partition.featureAxisPlanes=attempt.density;
        po.partition.maximumPieces=options.maximumNativePartitionPieces;
        po.partition.maximumHistoryWork=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
        po.partition.maximumSnapshotAuditBytes=options.maximumPrimitiveWorkingBytes;
        po.partition.retrySpanAwareVolumeReference=attempt.priority==Priority::CoarseGrid;
        if(policy==OcctPartitionPolicy::NativeConcaveFeatureAxes){
            po.useNativeKernelAdmission=options.useNativeKernelAdmission;
            po.maximumAdaptiveCuts=options.useNativeKernelAdmission&&attempt.density==16?16:4;
            // Initial feature cuts and bounded recovery cuts share this cap.
            // The native admission route can need more than 48 total planes.
            if(options.useNativeKernelAdmission)po.partition.maximumPlanes=64;
            if(attempt.recoverPlc&&!retainedRecoveryPlanes.empty()){
                po.partition.extraPlanes=retainedRecoveryPlanes;
                po.maximumAdaptiveCuts=0;
            }
        }
        if(policy==OcctPartitionPolicy::NativePrincipalFeatureAxes){
            po.useNativeKernelAdmission=true;po.maximumAdaptiveCuts=0;
            po.partition.maximumPlanes=64;
        }
        if(attempt.featureRecovery){
            po.useNativeKernelAdmission=true;po.repairSurfaceAliases=true;
            po.partition.meshConstructionCandidate=true;
            po.partition.includeCartesianMidplanes=false;
            // A disposable native split is a construction aid. Its small
            // integration/trim drift does not change the final original-CAD
            // node, facet, material, embedding or mesh-volume acceptance.
            po.partition.maximumRelativeVolumeChange=std::min(1e-4,options.maximumRelativeVolumeError*.01);
            po.maximumAdaptiveCuts=policy==OcctPartitionPolicy::NativeConcaveFeatureAxes?16:0;
        }
        po.boundary.linearDeflection=deflection;
        po.boundary.maximumChordError=report.surfaceChordErrorLimit;
        po.boundary.maximumNodes=o.maximumNodes;po.boundary.maximumTriangles=o.maximumCells/2;
        po.boundary.maximumOutputBytes=o.maximumOutputBytes;
        po.maximumWork=std::min(o.maximumMeshingWork,options.maximumValidationWork-work.count);
        if(attempt.liveRecovery){
            po.maximumWork=std::min<std::uint64_t>(po.maximumWork,90'000'000);
            po.useNativeKernelAdmission=true;
        }
        need(po.maximumWork>0,NativeCadMeshReason::BudgetExceeded);
        po.boundary.maximumWork=po.maximumWork;po.star.maximumWork=po.maximumWork;
        const auto pieceWork=options.useNativeKernelAdmission&&policy==OcctPartitionPolicy::NativeConcaveFeatureAxes
            ?std::max<std::uint64_t>(attempt.pieceWork,1000000):attempt.pieceWork;
        po.maximumPieceStarWork=std::min(pieceWork,po.maximumWork);
        po.star.maximumBoundaryNodes=o.maximumNodes;po.star.maximumBoundaryTriangles=o.maximumCells/2;
        po.star.maximumProposalSweeps=attempt.kernelSweeps;
        po.star.auditLimits.maximumTemporaryBytes=o.maximumAuditTemporaryBytes;
        po.star.auditLimits.maximumFaceUses=o.maximumAuditFaceUses;
        po.maximumNodes=o.maximumNodes;po.maximumCells=o.maximumCells;
        po.maximumOutputBytes=o.maximumOutputBytes;po.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
        po.maximumRelativeVolumeError=options.maximumRelativeVolumeError;po.cancellation=o.cancellation;
        if(options.improveNativeTetQuality)po.tetQualityTargetSize=o.targetSize;
        OcctPartitionRecoveryOptions recovery;
        recovery.enabled=attempt.recoverPlc||attempt.liveRecovery;
        recovery.useLiveConstraints=attempt.liveRecovery;
        recovery.useAdaptiveRefill=attempt.liveRecovery&&options.useAdaptiveTetRecovery;
        if(attempt.liveRecovery)recovery.maximumPieceWork=12'000'000;
        recovery.maximumSteinerCandidates=options.maximumEdgeRecoverySteinerCandidates;
        recovery.maximumPieceWork=std::min(recovery.maximumPieceWork,po.maximumWork);
        OcctPartitionRecoveryReceipt recovered;
        OcctStageTrace trace(attempt.name,view.body->tag());
        const auto result=recovery.enabled
            ?buildOcctPartitionVolume(model,view.body->tag(),po,recovery,body,&recovered)
            :buildOcctPartitionVolume(model,view.body->tag(),po,body);
        trace.finish(result.diagnostic);
        if(policy==OcctPartitionPolicy::NativeFeatureAxes&&attempt.density==4&&attempt.kernelSweeps==16){
            extendedKernelRequired=(result.reason==OcctPartitionMeshReason::StarFailed&&result.starReason==OcctStarReason::KernelNotFound)||
                (result.reason==OcctPartitionMeshReason::BudgetExceeded&&std::string_view(result.diagnostic)=="work-budget");
            featureDeflection=deflection;
            circularContainmentRequired=result.reason==OcctPartitionMeshReason::GeometryError&&
                (std::string_view(result.diagnostic)=="native-tet-centroid-outside"||
                 std::string_view(result.diagnostic)=="interior-node-outside-original-solid");
        }
        report.recoverySteinerNodes+=recovered.steinerNodes;
        report.partitionWork+=result.partitionWork;
        report.nativeCandidateQueries+=result.nativeCandidateQueries;
        report.surfaceDiagonalRepairs+=result.surfaceDiagonalRepairs;
        report.nativeSurfaceWork+=result.surfaceWork;report.nativeVolumeWork+=result.starWork;
        report.nativeSurfaceSeconds+=result.surfaceSeconds;report.nativeVolumeSeconds+=result.starSeconds;
        report.nativePartitionSeconds+=result.partitionSeconds;report.nativeAssemblySeconds+=result.assemblySeconds;
        report.partitionReason=result.diagnostic;
        report.partitionPolicy=attempt.name;
        report.partitionPieces=result.pieces;report.partitionInterfaces=result.interfaces;
        report.partitionVolumeChange=result.partitionVolumeChange;
        report.partitionVolumeAdmission=po.partition.maximumRelativeVolumeChange;
        // The returned attempt has already spent its work and wall time. Keep
        // its receipt before tick observes cancellation. If receipt allocation
        // fails, completed work must still consume the same cumulative cap.
        try{report.partitionAttemptReports.push_back({report.partitionPolicy,result.diagnostic,result.failedPieceTag,
            result.pieces,result.interfaces,result.workUsed,result.totalSeconds,deflection});}
        catch(...){work.tick(result.workUsed);throw;}
        work.tick(result.workUsed);
        // The earlier failed native attempt already paid for and checked these
        // original-body cuts. Replay that complete arrangement once with the
        // appended PLC recovery, retaining the earlier work charge and leaving
        // every established successful route unchanged.
        if(!attempt.recoverPlc&&policy==OcctPartitionPolicy::NativeConcaveFeatureAxes&&
           attempt.density==16&&options.useNativeKernelAdmission&&!result.published&&
           result.reason==OcctPartitionMeshReason::StarFailed&&
           result.starReason==OcctStarReason::KernelNotFound&&
           result.adaptiveCutReports.size()==po.maximumAdaptiveCuts&&po.maximumAdaptiveCuts>0){
            work.tick(result.adaptiveCutReports.size());
            retainedRecoveryPlanes.clear();
            retainedRecoveryPlanes.reserve(result.adaptiveCutReports.size());
            for(const auto& cut:result.adaptiveCutReports)retainedRecoveryPlanes.push_back(cut.plane);
            retainedRecoveryDeflection=deflection;
        }
        if(result.reason==OcctPartitionMeshReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
        if(result.reason==OcctPartitionMeshReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
        if(result.reason==OcctPartitionMeshReason::BudgetExceeded){
            // A local construction/search admission may fit a later strategy.
            // Its completed work stays charged to the shared cumulative cap.
            const auto why=std::string_view(result.diagnostic);
            if((attempt.liveRecovery||attempt.priority!=Priority::Normal)&&work.count<options.maximumValidationWork)break;
            if(work.count<options.maximumValidationWork&&(why=="work-budget"||why=="partition-budget")){
                admissionRefused=true;break;}
            throw Stop{NativeCadMeshReason::BudgetExceeded};
        }
        if(result.reason==OcctPartitionMeshReason::InternalError)throw Stop{NativeCadMeshReason::InternalError};
        if(!result.published){
            const bool refineSurface=result.reason==OcctPartitionMeshReason::GeometryError||
                result.reason==OcctPartitionMeshReason::VolumeMismatch||
                result.reason==OcctPartitionMeshReason::SurfaceFailed||
                (result.reason==OcctPartitionMeshReason::StarFailed&&result.starReason==OcctStarReason::BoundaryContact);
            if(refineSurface&&refinement+1<attempt.refinements){deflection*=.5;continue;}
            break;
        }
        report.route="native_partition_star";report.nativeSurfaceReason="none";report.nativeVolumeReason="none";
        if(recovered.piecesRecovered>0)report.route="native_partition_core";
        if(attempt.liveRecovery)report.route="native_partition_local_recovery";
        if(policy==OcctPartitionPolicy::NativePrincipalFeatureAxes||attempt.featureRecovery){
            report.cadVolume=result.cadVolume;report.surfaceDeflection=deflection;
        }
        if(recovered.piecesRecovered>0||attempt.priority==Priority::CoarseGrid)report.cadVolume=result.cadVolume;
        report.surfaceTriangles=result.surfaceTriangles;report.exactSurfacePairs=result.exactSurfacePairs;
        report.kernelTrials+=result.kernelTrials;report.meshVolume=result.meshVolume;
        report.nativeCentroidThreads=result.nativeCentroidValidation.threadsUsed;
        report.nativeCentroidsChecked=result.nativeCentroidValidation.nativeQueries;
        report.nativeCentroidReferenceQueries=result.nativeCentroidValidation.originalReferenceQueries;
        report.nativeCentroidGeometryPairs=result.nativeCentroidValidation.copiedGeometryValuePairs;
        report.nativeCentroidSourceGuard=result.nativeCentroidValidation.sourceModelUnmodified;
        report.maximumBoundaryNodeError=result.maximumBoundaryNodeError;
        report.maximumBoundarySampleError=result.maximumBoundarySampleError;
        report.surfaceDeflection=deflection;
        report.boundaryEmbeddingCertified=result.exteriorCertificate.certified;return true;
      }
    }
    if(admissionRefused&&!initialCartesianOnly)throw Stop{NativeCadMeshReason::BudgetExceeded};
    return false;
}
bool nativeLongitudinalFallback(const OcctModel& model,const View& view,const NativeCadMeshOptions& options,
    mesh::Mesh& body,NativeCadBodyMeshReport& report,Work& work) {
    using namespace detail;const auto& geometry=options.geometry;
    if(!options.useLongitudinalRecovery||!options.useNativeKernelAdmission||!options.useNativePartitionFallback)return false;
    const bool cartesian=std::none_of(view.fs.begin(),view.fs.end(),[](const GFace* face){return face->kind()==SurfaceKind::Cylinder;});
    Vec3 low,high;view.body->bbox(low,high);const auto span=high-low;
    unsigned axis=span.y>span.x?1:0;if(span.z>(axis==0?span.x:span.y))axis=2;
    const Vec3 normal=axis==0?Vec3{1,0,0}:axis==1?Vec3{0,1,0}:Vec3{0,0,1};
    struct Attempt {unsigned divisions;const char* nativeName;const char* cartesianName;};
    for(const auto attempt:std::array{Attempt{8,"longitudinal_8_front","cartesian_thirds_longitudinal_8_front"},
                                    Attempt{16,"longitudinal_16_front","cartesian_thirds_longitudinal_16_front"},
                                    Attempt{32,"longitudinal_32_front","cartesian_thirds_longitudinal_32_front"}}){
        const auto* name=cartesian?attempt.cartesianName:attempt.nativeName;
        work.tick();++report.partitionAttempts;
        OcctPartitionMeshOptions request;auto& partition=request.partition;
        // Noncylindrical solids have no native radial axis. Use a bounded
        // Cartesian subdivision rather than refusing that entire face family.
        partition.policy=cartesian?OcctPartitionPolicy::CartesianGrid:OcctPartitionPolicy::NativeConcaveFeatureAxes;
        partition.cartesianDivisions=3;partition.featureAxisPlanes=4;
        partition.includeCartesianMidplanes=false;partition.includePlanarSupportPlanes=true;
        partition.maximumPieces=std::min<std::uint64_t>(512,options.maximumNativePartitionPieces);
        partition.maximumPlanes=48;partition.maximumHistoryWork=10000000;
        // Conservation disagreements are checked by the existing independent
        // native trimming witness. No source tolerance/geometry is enlarged.
        partition.maximumRelativeVolumeChange=1e-6;partition.allowSampledTrimTolerance=!cartesian;
        partition.maximumPhysicalTrimDrift=report.surfaceChordErrorLimit;
        for(unsigned i=1;i<attempt.divisions;++i)partition.extraPlanes.push_back({low+span*(double(i)/attempt.divisions),normal});
        request.maximumWork=std::min(geometry.maximumMeshingWork,options.maximumValidationWork-work.count);
        need(request.maximumWork>0,NativeCadMeshReason::BudgetExceeded);
        request.maximumPieceStarWork=std::min<std::uint64_t>(5000000,request.maximumWork);
        request.maximumNodes=geometry.maximumNodes;request.maximumCells=geometry.maximumCells;
        request.maximumOutputBytes=geometry.maximumOutputBytes;request.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
        request.maximumRelativeVolumeError=options.maximumRelativeVolumeError;
        request.maximumNativeValidationThreads=options.maximumNativeValidationThreads;request.cancellation=geometry.cancellation;
        request.useNativeKernelAdmission=true;request.repairSurfaceAliases=true;
        request.boundary.maximumChordError=report.surfaceChordErrorLimit;
        request.boundary.linearDeflection=report.surfaceChordErrorLimit*.4;
        request.boundary.maximumNodes=std::min<std::uint64_t>(50000,geometry.maximumNodes);
        request.boundary.maximumTriangles=std::min<std::uint64_t>(100000,geometry.maximumCells/2);
        request.boundary.maximumWork=request.maximumWork;request.boundary.maximumOutputBytes=geometry.maximumOutputBytes;
        request.star.maximumWork=request.maximumWork;request.star.maximumWorkingBytes=options.maximumPrimitiveWorkingBytes;
        request.star.maximumBoundaryNodes=request.boundary.maximumNodes;request.star.maximumBoundaryTriangles=request.boundary.maximumTriangles;
        request.star.maximumNodes=geometry.maximumNodes;request.star.maximumCells=geometry.maximumCells;
        request.star.maximumOutputBytes=geometry.maximumOutputBytes;request.star.maximumProposalSweeps=16;
        request.star.auditLimits.maximumTemporaryBytes=geometry.maximumAuditTemporaryBytes;
        request.star.auditLimits.maximumFaceUses=geometry.maximumAuditFaceUses;
        OcctPartitionRecoveryOptions recovery;recovery.enabled=true;recovery.useAdvancingFront=true;
        recovery.maximumFrontSeconds=cartesian?15.:3.;
        recovery.onlyFinalAdaptiveAttempt=false;recovery.maximumPieceWork=std::min<std::uint64_t>(3000000,request.maximumWork);
        OcctPartitionRecoveryReceipt recovered;
        const auto result=buildOcctPartitionVolume(model,view.body->tag(),request,recovery,body,&recovered);
        report.partitionWork+=result.partitionWork;
        report.nativeSurfaceWork+=result.surfaceWork;report.nativeVolumeWork+=result.starWork;
        report.nativeSurfaceSeconds+=result.surfaceSeconds;report.nativeVolumeSeconds+=result.starSeconds;
        report.nativePartitionSeconds+=result.partitionSeconds;report.nativeAssemblySeconds+=result.assemblySeconds;
        report.nativeCandidateQueries+=result.nativeCandidateQueries;report.surfaceDiagonalRepairs+=result.surfaceDiagonalRepairs;
        report.partitionReason=result.diagnostic;report.partitionPolicy=name;
        report.partitionPieces=result.pieces;report.partitionInterfaces=result.interfaces;
        report.partitionVolumeChange=result.partitionVolumeChange;report.partitionVolumeAdmission=partition.maximumRelativeVolumeChange;
        report.sampledPartitionTrimWitness=result.trimTolerance.admitted;
        report.partitionTrimSamples=result.trimTolerance.samples;
        report.maximumPartitionTrimDrift=result.trimTolerance.maximumPhysicalDrift;
        report.maximumPartitionTrimToleranceRatio=result.trimTolerance.maximumToleranceRatio;
        // Preserve the cancelled attempt's partial stage receipts before
        // observing its stop token, without losing work on allocation failure.
        try{report.partitionAttemptReports.push_back({name,result.diagnostic,result.failedPieceTag,result.pieces,
            result.interfaces,result.workUsed,result.totalSeconds,request.boundary.linearDeflection});}
        catch(...){work.tick(result.workUsed);throw;}
        work.tick(result.workUsed);
        if(result.reason==OcctPartitionMeshReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
        if(result.reason==OcctPartitionMeshReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
        if(result.reason==OcctPartitionMeshReason::InternalError)throw Stop{NativeCadMeshReason::InternalError};
        if(!result.published)continue;
        report.route=cartesian?"native_cartesian_front":"native_longitudinal_front";report.nativeSurfaceReason="none";report.nativeVolumeReason="none";
        report.cadVolume=result.cadVolume;report.meshVolume=result.meshVolume;report.surfaceTriangles=result.surfaceTriangles;
        report.exactSurfacePairs=result.exactSurfacePairs;report.kernelTrials+=result.kernelTrials;
        report.maximumBoundaryNodeError=result.maximumBoundaryNodeError;report.maximumBoundarySampleError=result.maximumBoundarySampleError;
        report.surfaceDeflection=request.boundary.linearDeflection;report.boundaryEmbeddingCertified=result.exteriorCertificate.certified;
        report.nativeCentroidThreads=result.nativeCentroidValidation.threadsUsed;
        report.nativeCentroidsChecked=result.nativeCentroidValidation.nativeQueries;
        report.nativeCentroidReferenceQueries=result.nativeCentroidValidation.originalReferenceQueries;
        report.nativeCentroidGeometryPairs=result.nativeCentroidValidation.copiedGeometryValuePairs;
        report.nativeCentroidSourceGuard=result.nativeCentroidValidation.sourceModelUnmodified;
        return true;
    }
    return false;
}
// Cost counters concern both attempted routes. Geometry, quality and source
// certificates remain those of the route that is actually published.
bool accumulateSourceMismatchPriority(NativeCadSourceMismatchPriorityReport& target,
    const NativeCadSourceMismatchPriorityReport& source,bool latest=true) noexcept {
    const auto counters=std::array{
        &NativeCadSourceMismatchPriorityReport::attempts,&NativeCadSourceMismatchPriorityReport::completedAttempts,
        &NativeCadSourceMismatchPriorityReport::requestedPoints,&NativeCadSourceMismatchPriorityReport::insideSourceOutsideCad,
        &NativeCadSourceMismatchPriorityReport::outsideSource,&NativeCadSourceMismatchPriorityReport::ambiguousSource,
        &NativeCadSourceMismatchPriorityReport::prioritizedFacets,&NativeCadSourceMismatchPriorityReport::insideWitnessesNearMissingFacets,
        &NativeCadSourceMismatchPriorityReport::work};
    for(const auto member:counters)if(source.*member>UINT64_MAX-target.*member)return false;
    const bool retainDiagnostic=source.attempts&&(latest||!target.attempts);
    for(const auto member:counters)target.*member+=source.*member;
    target.seconds+=source.seconds;target.priorityApplied|=source.priorityApplied;
    target.maximumWorkingPayloadEstimate=std::max(target.maximumWorkingPayloadEstimate,source.maximumWorkingPayloadEstimate);
    if(retainDiagnostic){target.diagnostic=source.diagnostic;target.fallbackReason=source.fallbackReason;
        target.sourceGeneration=source.sourceGeneration;target.sourceMeshHash=source.sourceMeshHash;}
    return true;
}
bool accumulateInitialFrontTrial(NativeCadBodyMeshReport& result,const NativeCadBodyMeshReport& trial) noexcept {
    const std::array workCounters{
        &NativeCadBodyMeshReport::nativeSurfaceWork,&NativeCadBodyMeshReport::nativeVolumeWork,
        &NativeCadBodyMeshReport::partitionWork,&NativeCadBodyMeshReport::boxContactWork,
        &NativeCadBodyMeshReport::contactCylinderWork,&NativeCadBodyMeshReport::surfaceAttempts,
        &NativeCadBodyMeshReport::rebuiltSurfaceCharts,&NativeCadBodyMeshReport::exactSurfacePairs,
        &NativeCadBodyMeshReport::kernelTrials,&NativeCadBodyMeshReport::partitionAttempts,
        &NativeCadBodyMeshReport::partitionTrimSamples,&NativeCadBodyMeshReport::surfaceDiagonalRepairs,
        &NativeCadBodyMeshReport::nativeCentroidsChecked,&NativeCadBodyMeshReport::nativeCentroidReferenceQueries,
        &NativeCadBodyMeshReport::nativeCentroidExactReuses,&NativeCadBodyMeshReport::nativeCentroidGeometryPairs,
        &NativeCadBodyMeshReport::centroidsWithinChordTolerance,&NativeCadBodyMeshReport::nativeCentroidDistanceQueries,
        &NativeCadBodyMeshReport::nativeChordSamplesChecked,&NativeCadBodyMeshReport::chordSamplesWithinTolerance,
        &NativeCadBodyMeshReport::nativeCandidateQueries,&NativeCadBodyMeshReport::nativeCandidateRayAdmissions,
        &NativeCadBodyMeshReport::nativeFinalRayAdmissions};
    for(const auto member:workCounters){
        if(trial.*member>UINT64_MAX-result.*member)return false;
        result.*member+=trial.*member;
    }
    result.nativeSurfaceSeconds+=trial.nativeSurfaceSeconds;
    result.nativeVolumeSeconds+=trial.nativeVolumeSeconds;
    result.nativePartitionSeconds+=trial.nativePartitionSeconds;
    result.nativeAssemblySeconds+=trial.nativeAssemblySeconds;
    if(!accumulateSourceMismatchPriority(result.sourceMismatchPriority,trial.sourceMismatchPriority,false))return false;
    return true;
}
bool accumulateInitialFrontTrial(NativeCadMeshOutcome& result,const NativeCadMeshOutcome& trial) noexcept {
    const std::array queryCounters{
        &NativeCadMeshOutcome::nativeProjectionQueries,&NativeCadMeshOutcome::nativeProjectionInitializations,
        &NativeCadMeshOutcome::nativeProjectionReuses,&NativeCadMeshOutcome::nativeTrimmedProjectionQueries,
        &NativeCadMeshOutcome::nativeTrimmedProjectionMemoHits};
    for(const auto member:queryCounters){
        if(trial.*member>UINT64_MAX-result.*member)return false;
        result.*member+=trial.*member;
    }
    result.preparationSeconds+=trial.preparationSeconds;
    result.generationSeconds+=trial.generationSeconds;
    result.validationSeconds+=trial.validationSeconds;
    result.auditSeconds+=trial.auditSeconds;
    result.qualitySeconds+=trial.qualitySeconds;
    for(auto& body:result.bodies){
        const auto found=std::find_if(trial.bodies.begin(),trial.bodies.end(),[&](const auto& previous){
            return previous.solidTag==body.solidTag;
        });
        if(found!=trial.bodies.end()&&!accumulateInitialFrontTrial(body,*found))return false;
    }
    return true;
}
}
namespace detail {
namespace {
struct ExperimentalWorkClock {
    std::uint64_t& target;const Work& source;std::uint64_t began;
    ExperimentalWorkClock(std::uint64_t& value,const Work& work):target(value),source(work),began(work.count){}
    ~ExperimentalWorkClock(){target+=source.count-began;}
};
struct ExperimentalFinalValidationClock {
    double& native;double& combined;Clock::time_point began=Clock::now();
    ExperimentalFinalValidationClock(double& value,double& all):native(value),combined(all){}
    ~ExperimentalFinalValidationClock(){const auto seconds=elapsed(began);native+=seconds;combined+=seconds;}
};
void experimentalRequest(const OcctModel& model,const NativeCadMeshOptions& o) {
    need(model.solids().size()==1,NativeCadMeshReason::UnsupportedBody);
    need(o.elements==algo::PrimitiveElements::Tet4&&
         o.assemblyPolicy==NativeCadAssemblyPolicy::ConformingDomain&&
         o.geometry.strategy==algo::GeometryStrategy::Auto&&o.geometry.bodyControls.empty()&&
         !o.geometry.spatialField&&o.geometry.maximumElementSizeRatio==0&&o.geometry.warningElementSizeRatio==0&&
         o.faceSizes.empty()&&o.sizeBoxes.empty()&&o.minimumSize==0&&
         !o.allowCentroidsWithinChordTolerance&&!o.recoverBoundaryBeforeInteriorSites&&!o.useThinRegionOrdering&&
         !o.separateMatchedNativeFaceContacts&&!o.separateMatchedBoxFaceContacts&&!o.separateLowerDimensionalContacts&&
         !o.useLongitudinalRecovery&&!o.optimizeProfileInterior&&!o.useLocalDelaunayRefinement&&
         !o.improveNativeTetQuality&&!o.useLiveMaterialRecovery&&o.curvaturePointsPerTurn==0&&
         o.geometry.fullBoundaryAudit&&o.useAdvancingInteriorFront.value_or(true),
         NativeCadMeshReason::UnsupportedControl);
    need(finite(o.geometry.targetSize)&&o.geometry.targetSize>0&&finite(o.maximumChordError)&&o.maximumChordError>=0&&
         finite(o.maximumRelativeVolumeError)&&o.maximumRelativeVolumeError>0&&o.maximumRelativeVolumeError<1&&
         finite(o.geometry.minimumElementQuality)&&o.geometry.minimumElementQuality>=0&&o.geometry.minimumElementQuality<=1&&
         finite(o.geometry.warningElementQuality)&&o.geometry.warningElementQuality>=0&&o.geometry.warningElementQuality<=1&&
         o.geometry.threads>=0&&o.geometry.threads<=1024&&o.maximumNativeValidationThreads>=1&&o.maximumNativeValidationThreads<=8,
         NativeCadMeshReason::InvalidRequest);
    need(o.geometry.maximumNodes>=4&&o.geometry.maximumCells>=4&&o.geometry.maximumOutputBytes&&
         o.maximumPrimitiveWorkingBytes&&o.maximumValidationWork&&o.geometry.maximumMeshingWork&&
         o.geometry.maximumAuditTemporaryBytes&&o.geometry.maximumAuditFaceUses,
         NativeCadMeshReason::BudgetExceeded);
}
NativeCadMeshOptions experimentalOptions(const NativeCadMeshOptions& o) {
    auto result=o;result.useSpatialSizing=true;result.useAdvancingInteriorFront=true;
    return result;
}
void experimentalShellNodes(const OcctModel& model,const mesh::Mesh& shell,
    NativeCadBodyMeshReport& report,Work& work) {
    const auto* solid=model.solids().front();View view(model,solid);
    need(shell.nodeCount()>=4&&shell.cellCount()>=4,NativeCadMeshReason::GeometryError);
    need(std::uint64_t(shell.nodeCount())<=work.o.geometry.maximumNodes&&
         std::uint64_t(shell.cellCount())<=work.o.geometry.maximumCells/2,
         NativeCadMeshReason::BudgetExceeded);
    const auto bytes=payload(shell.nodeCount(),shell.cellCount(),shell.connectivityCount());
    need(bytes<=work.o.geometry.maximumOutputBytes&&bytes<=work.o.maximumPrimitiveWorkingBytes/8,
         NativeCadMeshReason::BudgetExceeded);
    std::set<int> faces,edges,vertices,usedFaces;
    std::map<int,std::set<int>> faceEdges,faceVertices;
    std::map<int,int> faceSenses;
    for(auto entity:view.fs)faces.insert(entity->tag());
    for(auto entity:view.es)edges.insert(entity->tag());
    for(auto entity:view.vs)vertices.insert(entity->tag());
    for(const auto& use:model.faceUses(solid->tag())){
        work.tick();need(use.sense==1||use.sense==-1,NativeCadMeshReason::GeometryError);
        const auto [where,inserted]=faceSenses.emplace(use.faceTag,use.sense);
        need(inserted||where->second==use.sense,NativeCadMeshReason::GeometryError);
    }
    for(const auto face:faces){
        work.tick();need(faceSenses.contains(face),NativeCadMeshReason::GeometryError);
        for(const auto& wire:model.boundaryUses(face))for(const auto& use:wire.edges){
            work.tick();faceEdges[face].insert(use.edgeTag);
            if(use.startVertexTag>=0)faceVertices[face].insert(use.startVertexTag);
            if(use.endVertexTag>=0)faceVertices[face].insert(use.endVertexTag);
        }
    }
    for(Index i=0;i<shell.nodeCount();++i){
        work.tick();const auto c=shell.nodeClass(i);
        need(finite(shell.node(i))&&((c.dim==0&&vertices.contains(c.tag))||
             (c.dim==1&&edges.contains(c.tag))||(c.dim==2&&faces.contains(c.tag))),NativeCadMeshReason::GeometryError);
    }
    for(Index i=0;i<shell.cellCount();++i){
        work.tick();const auto& cell=shell.cell(i);
        need(cell.type==mesh::CellType::Tri3&&cell.onEntity.dim==2&&faces.contains(cell.onEntity.tag),
             NativeCadMeshReason::GeometryError);
        need(cell.first>=0&&shell.connectivityCount()>=3&&cell.first<=shell.connectivityCount()-3,
             NativeCadMeshReason::GeometryError);
        const auto* ids=shell.cellNodes(i);
        for(unsigned j=0;j<3;++j){
            need(ids[j]>=0&&ids[j]<shell.nodeCount(),NativeCadMeshReason::GeometryError);
            const auto c=shell.nodeClass(ids[j]);const auto face=cell.onEntity.tag;
            need((c.dim==2&&c.tag==face)||(c.dim==1&&faceEdges[face].contains(c.tag))||
                 (c.dim==0&&faceVertices[face].contains(c.tag)),NativeCadMeshReason::GeometryError);
        }
        const auto a=shell.node(ids[0]),b=shell.node(ids[1]),c=shell.node(ids[2]);
        const auto normal=(b-a).cross(c-a);const auto center=(a+b+c)/3.;
        Vec2 uv;Vec3 projected;const auto* face=model.face(cell.onEntity.tag);work.tick(2);
        bool located=face->projectPoint(center,uv,projected);
        if(!located){
            Vec3 closest;
            located=closestPointOnOcctFace(model,cell.onEntity.tag,center,closest)&&
                    face->projectPoint(closest,uv,projected);
        }
        need(located,NativeCadMeshReason::GeometryError);
        const auto outward=face->normalAt(uv)*double(faceSenses.at(cell.onEntity.tag));
        const auto n2=normal.norm2(),o2=outward.norm2(),alignment=normal.dot(outward);
        need(finite(normal)&&finite(outward)&&finite(n2)&&finite(o2)&&finite(alignment)&&n2>0&&o2>0&&
             alignment>1e-12*std::sqrt(n2)*std::sqrt(o2),NativeCadMeshReason::GeometryError);
        usedFaces.insert(cell.onEntity.tag);
    }
    need(usedFaces==faces,NativeCadMeshReason::GeometryError);
    // Reuse the ordinary assembly node and trimmed-face checks. The exact
    // shell and all four facet samples are checked by the shared front next.
    mesh::Mesh checked;append(model,view,Recognition{},shell,checked,report,work,true,false);
}
using ExperimentalNodeKey=std::tuple<std::uint64_t,std::uint64_t,std::uint64_t,int,int>;
ExperimentalNodeKey experimentalNodeKey(Vec3 p,mesh::Classification c) {
    return {std::bit_cast<std::uint64_t>(p.x),std::bit_cast<std::uint64_t>(p.y),
            std::bit_cast<std::uint64_t>(p.z),c.dim,c.tag};
}
bool exactExperimentalBoundary(const mesh::Mesh& source,const mesh::Mesh& candidate,Work& work) {
    std::map<ExperimentalNodeKey,Index> sourceNodes;
    std::vector<Index> remap(std::size_t(candidate.nodeCount()),kInvalidIndex);
    std::vector<bool> found(std::size_t(source.nodeCount()));
    for(Index i=0;i<source.nodeCount();++i){work.tick();
        if(!sourceNodes.emplace(experimentalNodeKey(source.node(i),source.nodeClass(i)),i).second)return false;}
    for(Index i=0;i<candidate.nodeCount();++i){work.tick();
        if(candidate.nodeClass(i).dim==3)continue;
        const auto it=sourceNodes.find(experimentalNodeKey(candidate.node(i),candidate.nodeClass(i)));
        if(it==sourceNodes.end()||found[it->second])return false;
        found[it->second]=true;remap[i]=it->second;
    }
    if(std::ranges::any_of(found,[](bool value){return !value;}))return false;
    using Facet=std::tuple<int,std::array<Index,3>>;
    const auto facets=[&](const mesh::Mesh& value,bool mapped,std::set<Facet>& result){
        for(Index i=0;i<value.cellCount();++i){work.tick();const auto& cell=value.cell(i);
            if(cell.onEntity.dim==3)continue;
            if(cell.type!=mesh::CellType::Tri3||cell.onEntity.dim!=2)return false;
            const auto* ids=value.cellNodes(i);std::array<Index,3> f;
            for(unsigned j=0;j<3;++j){if(ids[j]<0||ids[j]>=value.nodeCount())return false;
                f[j]=mapped?remap[ids[j]]:ids[j];if(f[j]==kInvalidIndex)return false;}
            const auto first=std::min_element(f.begin(),f.end())-f.begin();
            const std::array<Index,3> cycle{f[first],f[(first+1)%3],f[(first+2)%3]};
            if(!result.emplace(cell.onEntity.tag,cycle).second)return false;
        }
        return true;
    };
    std::set<Facet> original,final;
    return facets(source,false,original)&&facets(candidate,true,final)&&original==final;
}
std::uint64_t retainedExperimentalPoints(const mesh::Mesh& mesh,int tag,std::span<const Vec3> points,Work& work) {
    std::map<ExperimentalNodeKey,std::size_t> requested;
    for(std::size_t i=0;i<points.size();++i){work.tick();requested.emplace(experimentalNodeKey(points[i],{3,tag}),i);}
    std::vector<bool> used(points.size());
    for(Index i=0;i<mesh.cellCount();++i){work.tick();if(mesh.cell(i).type!=mesh::CellType::Tet4)continue;
        const auto* ids=mesh.cellNodes(i);for(unsigned j=0;j<4;++j){
            const auto it=requested.find(experimentalNodeKey(mesh.node(ids[j]),mesh.nodeClass(ids[j])));
            if(it!=requested.end())used[it->second]=true;}}
    return std::count(used.begin(),used.end(),true);
}
void experimentalBodyReport(NativeCadBodyMeshReport& report,const OcctFrontOutcome& built) {
    report.route="native_spatial_sizing";report.reason=built.reason;report.nativeSurfaceReason=built.surfaceDiagnostic;
    report.nativeVolumeReason=built.diagnostic;report.meshVolume=built.meshVolume;report.surfaceChordErrorLimit=built.chord;
    report.effectiveMaximumChordError=built.chord;report.chordErrorPolicy="experimental_fixed_source_chord";
    report.sourceShell=built.sourceShell;report.initialFront=built.initialFront;report.initialTopologyQuality=built.initialTopologyQuality;
    report.constraintRecovery=built.constraintRecovery;report.recoveryRegions=built.regionRecovery;
    report.nativeSurfaceWork=built.surfaceWork;report.nativeVolumeWork=built.workUsed-built.surfaceWork;
    report.nativeSurfaceSeconds=built.surfaceSeconds;report.nativeVolumeSeconds=built.volumeSeconds;
    report.surfaceTriangles=built.surfaceTriangles;report.maximumBoundaryNodeError=std::max(report.maximumBoundaryNodeError,built.maximumNodeError);
    report.maximumBoundarySampleError=built.maximumFacetError;report.boundaryEmbeddingCertified=built.sourceShell.accepted;
    report.materialClassification=built.materialClassification;report.sourceMismatchPriority=built.sourceMismatchPriority;
    report.nativeCandidateQueries=built.nativeQueries;report.nativeCentroidThreads=built.nativeValidation.threadsUsed;
    report.nativeCentroidsChecked=built.nativeValidation.points;report.nativeCentroidSourceGuard=built.nativeValidation.sourceModelUnmodified;
    report.nativeCentroidReferenceQueries=built.nativeValidation.originalReferenceQueries;
    report.nativeCentroidGeometryPairs=built.nativeValidation.copiedGeometryValuePairs;
    report.nativeCentroidExactReuses=built.nativeValidation.strictAdmissionReuses;
    report.surfaceSpacing=built.surfaceSpacing;
}
} // namespace

NativeCadMeshReason recognizeWholeBodyPrimitive(const OcctModel& model, int bodyTag,
    const NativeCadMeshOptions& options, WholeBodyPrimitive& destination) noexcept {
    try {
        Work work{options};
        work.tick();
        const auto* body = model.solid(bodyTag);
        need(body != nullptr, NativeCadMeshReason::UnsupportedBody);
        const View view(model, body);
        const auto entities = view.fs.size() + view.es.size() + view.vs.size();
        need(entities <= options.geometry.maximumAnalysisWork &&
            entities <= options.maximumPrimitiveWorkingBytes / 128, NativeCadMeshReason::BudgetExceeded);
        auto result = recognize(model, view, options, &work);
        need(result.analytic, NativeCadMeshReason::UnsupportedBody);
        destination = {result.shape, std::move(result.faces), work.count};
        return NativeCadMeshReason::None;
    } catch (const Stop& stopped) {
        return stopped.reason;
    } catch (const Standard_OutOfMemory&) {
        return NativeCadMeshReason::AllocationFailed;
    } catch (const std::bad_alloc&) {
        return NativeCadMeshReason::AllocationFailed;
    } catch (const Standard_Failure&) {
        return NativeCadMeshReason::GeometryError;
    } catch (...) {
        return NativeCadMeshReason::InternalError;
    }
}

NativeCadMeshReason bindWholeBodyPrimitive(const OcctModel& model, int bodyTag,
    const NativeCadMeshOptions& options, double chordError, const WholeBodyPrimitive& primitive,
    const mesh::Mesh& source, mesh::Mesh& destination) noexcept {
    try {
        Work work{options, primitive.recognitionWork};
        const auto* body = model.solid(bodyTag);
        need(body != nullptr, NativeCadMeshReason::UnsupportedBody);
        const View view(model, body);
        const Recognition recognition{primitive.shape, primitive.faceTags, true};
        NativeCadBodyMeshReport report;
        report.surfaceChordErrorLimit = chordError;
        mesh::Mesh result;
        // A chord on the inner wall can place a nearby annular cap facet
        // center over the hole. Measure distance to the trimmed native face.
        append(model, view, recognition, source, result, report, work, false, false, true);
        need(report.maximumBoundarySampleError <= chordError, NativeCadMeshReason::GeometryError);
        work.tick();
        destination.swap(result);
        return NativeCadMeshReason::None;
    } catch (const Stop& stopped) {
        return stopped.reason;
    } catch (const Standard_OutOfMemory&) {
        return NativeCadMeshReason::AllocationFailed;
    } catch (const std::bad_alloc&) {
        return NativeCadMeshReason::AllocationFailed;
    } catch (const Standard_Failure&) {
        return NativeCadMeshReason::GeometryError;
    } catch (...) {
        return NativeCadMeshReason::InternalError;
    }
}

ExperimentalCadBoundaryOutcome prepareExperimentalCadBoundaryImpl(const OcctModel& model,const mesh::Mesh* supplied,
    const NativeCadMeshOptions& input,ExperimentalCadBoundary& destination) noexcept {
    ExperimentalCadBoundaryOutcome result;const auto started=Clock::now();NativeCadMeshOptions o;Work work{o};
    try {
        o=experimentalOptions(input);
        experimentalRequest(model,input);work.tick();
        NativeCadBodyMeshReport checked;
        if(supplied)experimentalShellNodes(model,*supplied,checked,work);
        mesh::Mesh boundary,unused;OcctFrontReplayContext context;
        context.prepareOnly=true;context.replayBoundary=supplied;context.capturedBoundary=&boundary;
        const auto built=buildOcctFrontVolume(model,model.solids().front()->tag(),o,
            std::min(o.maximumValidationWork-work.count,o.geometry.maximumMeshingWork),unused,0,
            OcctFrontSurface::SpatialSizing,false,&context);
        result.reason=built.reason;result.diagnostic=built.diagnostic;result.sourceShell=built.sourceShell;
        result.maximumNodeError=std::max(checked.maximumBoundaryNodeError,built.maximumNodeError);
        result.maximumFacetError=built.maximumFacetError;work.tick(built.workUsed);
        if(context.prepared){
            ExperimentalCadBoundary prepared;prepared.solidTag=model.solids().front()->tag();prepared.modelIdentity=model.identity();
            prepared.targetSize=o.geometry.targetSize;prepared.maximumChordError=built.chord;
            prepared.maximumRelativeVolumeError=o.maximumRelativeVolumeError;prepared.boundary.swap(boundary);
            result.nodes=prepared.boundary.nodeCount();result.triangles=prepared.boundary.cellCount();
            destination.boundary.swap(prepared.boundary);destination.solidTag=prepared.solidTag;
            destination.targetSize=prepared.targetSize;destination.maximumChordError=prepared.maximumChordError;
            destination.maximumRelativeVolumeError=prepared.maximumRelativeVolumeError;destination.modelIdentity=prepared.modelIdentity;
            result.prepared=true;result.destinationUnchanged=false;result.rebound=supplied!=nullptr;
        }
    }catch(const Stop& stopped){result.reason=stopped.reason;result.diagnostic=nativeCadMeshReasonName(stopped.reason);}
     catch(const Standard_OutOfMemory&){result.reason=NativeCadMeshReason::AllocationFailed;result.diagnostic="allocation_failed";}
     catch(const std::bad_alloc&){result.reason=NativeCadMeshReason::AllocationFailed;result.diagnostic="allocation_failed";}
     catch(const Standard_Failure&){result.reason=NativeCadMeshReason::GeometryError;result.diagnostic="experimental_boundary_native_query_failed";}
     catch(...){result.reason=NativeCadMeshReason::InternalError;result.diagnostic="experimental_boundary_internal_error";}
    result.work=work.count;result.seconds=elapsed(started);return result;
}

ExperimentalCadInitialPointsOutcome generateExperimentalCadInitialPointsImpl(const OcctModel& model,
    const ExperimentalCadBoundary& snapshot,const NativeCadMeshOptions& input) noexcept {
    ExperimentalCadInitialPointsOutcome result;const auto started=Clock::now();NativeCadMeshOptions o;Work work{o};
    auto& extra=result.stages;
    try {
        o=experimentalOptions(input);
        experimentalRequest(model,input);work.tick();
        need(snapshot.solidTag==model.solids().front()->tag()&&finite(snapshot.maximumChordError)&&snapshot.maximumChordError>0&&
             snapshot.targetSize==o.geometry.targetSize&&snapshot.maximumRelativeVolumeError==o.maximumRelativeVolumeError&&
             (o.maximumChordError==0||o.maximumChordError==snapshot.maximumChordError),NativeCadMeshReason::InvalidRequest);
        o.maximumChordError=snapshot.maximumChordError;
        NativeCadBodyMeshReport checked;
        {PhaseTimer sourceTimer(extra.sourceSeconds);ExperimentalWorkClock sourceWork(extra.sourceWork,work);
         experimentalShellNodes(model,snapshot.boundary,checked,work);}
        mesh::Mesh unused;OcctFrontReplayContext context;context.replayBoundary=&snapshot.boundary;
        context.initialPointsOnly=true;context.report=&extra;
        const auto built=buildOcctFrontVolume(model,snapshot.solidTag,o,
            std::min(o.maximumValidationWork-work.count,o.geometry.maximumMeshingWork),unused,0,
            OcctFrontSurface::SpatialSizing,false,&context);
        result.reason=built.reason;result.diagnostic=built.diagnostic;result.sourceShell=built.sourceShell;
        result.initialFront=built.initialFront;result.initialTopologyQuality=built.initialTopologyQuality;
        work.tick(built.workUsed);
        need(context.initialPointsPrepared&&extra.initialPointsAvailable&&extra.boundaryRevalidated&&extra.boundaryUnchanged,
             built.reason==NativeCadMeshReason::None?NativeCadMeshReason::InternalError:built.reason);
        // This result has no mesh destination, volume audit or publication
        // state. Only the immutable source and ordered placement are admitted.
        need(!built.published&&unused.nodeCount()==0&&unused.cellCount()==0&&
             extra.recoveryWork==0&&extra.recoverySeconds==0&&extra.fillSeconds==0&&extra.validationSeconds==0,
             NativeCadMeshReason::InternalError);
        need(extra.initialPoints.size()<=o.geometry.maximumOutputBytes/24,NativeCadMeshReason::BudgetExceeded);
        work.tick();result.generated=true;result.reason=NativeCadMeshReason::None;
    }catch(const Stop& stopped){result.reason=stopped.reason;
        if(std::string_view(result.diagnostic)=="not_started"||std::string_view(result.diagnostic)=="initial_points_generated")
            result.diagnostic=nativeCadMeshReasonName(stopped.reason);}
     catch(const Standard_OutOfMemory&){result.reason=NativeCadMeshReason::AllocationFailed;result.diagnostic="allocation_failed";}
     catch(const std::bad_alloc&){result.reason=NativeCadMeshReason::AllocationFailed;result.diagnostic="allocation_failed";}
     catch(const Standard_Failure&){result.reason=NativeCadMeshReason::GeometryError;result.diagnostic="experimental_initial_points_native_query_failed";}
     catch(...){result.reason=NativeCadMeshReason::InternalError;result.diagnostic="experimental_initial_points_internal_error";}
    if(!result.generated){std::vector<Vec3>().swap(extra.initialPoints);extra.initialPointsAvailable=false;}
    extra.diagnostic=result.diagnostic;result.work=work.count;
    result.seconds=elapsed(started);extra.totalSeconds=result.seconds;return result;
}

ExperimentalCadVolumeOutcome replayExperimentalCadVolumeImpl(const OcctModel& model,const ExperimentalCadBoundary& snapshot,
    const NativeCadMeshOptions& input,ExperimentalInteriorMode mode,std::span<const Vec3> points,mesh::Mesh& destination) noexcept {
    ExperimentalCadVolumeOutcome result;const auto started=Clock::now();NativeCadMeshOptions o;Work work{o};
    auto& out=result.native;auto& extra=result.experimental;extra.mode=mode;extra.suppliedPoints=points.size();
    try {
        o=experimentalOptions(input);
        experimentalRequest(model,input);work.tick();
        need(mode==ExperimentalInteriorMode::Classical||mode==ExperimentalInteriorMode::Supplied,NativeCadMeshReason::InvalidRequest);
        need(mode==ExperimentalInteriorMode::Supplied||points.empty(),NativeCadMeshReason::InvalidRequest);
        need(snapshot.solidTag==model.solids().front()->tag()&&finite(snapshot.maximumChordError)&&snapshot.maximumChordError>0&&
             snapshot.targetSize==o.geometry.targetSize&&snapshot.maximumRelativeVolumeError==o.maximumRelativeVolumeError&&
             (o.maximumChordError==0||o.maximumChordError==snapshot.maximumChordError),NativeCadMeshReason::InvalidRequest);
        o.maximumChordError=snapshot.maximumChordError;
        out.bodies.emplace_back();auto& bodyReport=out.bodies.back();bodyReport.solidTag=snapshot.solidTag;
        bodyReport.cadVolume=model.volume(snapshot.solidTag);
        {PhaseTimer sourceTimer(extra.sourceSeconds);ExperimentalWorkClock sourceWork(extra.sourceWork,work);
         experimentalShellNodes(model,snapshot.boundary,bodyReport,work);}
        const auto sourceAdmissionSeconds=extra.sourceSeconds;
        mesh::Mesh body;OcctFrontReplayContext context;context.replayBoundary=&snapshot.boundary;
        context.supplied=mode==ExperimentalInteriorMode::Supplied;context.initialPoints=points;context.report=&extra;
        const auto built=buildOcctFrontVolume(model,snapshot.solidTag,o,
            std::min(o.maximumValidationWork-work.count,o.geometry.maximumMeshingWork),body,0,
            OcctFrontSurface::SpatialSizing,false,&context);
        experimentalBodyReport(bodyReport,built);extra.diagnostic=built.diagnostic;
        out.generationSeconds=built.volumeSeconds;
        out.preparationSeconds=sourceAdmissionSeconds+built.surfaceSeconds;work.tick(built.workUsed);
        need(built.published,built.reason);
        mesh::Mesh local;
        {
        ExperimentalFinalValidationClock validating(out.validationSeconds,extra.validationSeconds);
        const View view(model,model.solid(snapshot.solidTag));
        append(model,view,Recognition{},body,local,bodyReport,work,true,false);
        extra.boundaryUnchanged=exactExperimentalBoundary(snapshot.boundary,local,work);
        if(!extra.boundaryUnchanged)extra.diagnostic="experimental_boundary_changed";
        need(extra.boundaryUnchanged,NativeCadMeshReason::GeometryError);
        if(mode==ExperimentalInteriorMode::Supplied){
            extra.retainedPoints=retainedExperimentalPoints(local,snapshot.solidTag,points,work);
            extra.allSuppliedPointsRetained=extra.retainedPoints==points.size();
            if(!extra.allSuppliedPointsRetained)extra.diagnostic="experimental_supplied_point_not_retained";
            need(extra.allSuppliedPointsRetained,NativeCadMeshReason::MeshingFailed);
        }
        bodyReport.relativeVolumeError=std::abs(bodyReport.meshVolume-bodyReport.cadVolume)/bodyReport.cadVolume;
        need(bodyReport.relativeVolumeError<=o.maximumRelativeVolumeError,NativeCadMeshReason::GeometryError);
        need(bodyReport.maximumBoundarySampleError<=std::max(built.chord*1.01,1e-7),NativeCadMeshReason::GeometryError);
        }
        mesh::LinearVolumeAuditLimits limits;limits.maximumTemporaryBytes=o.geometry.maximumAuditTemporaryBytes;
        limits.maximumFaceUses=o.geometry.maximumAuditFaceUses;limits.cancellation=o.geometry.cancellation;
        const auto auditStarted=Clock::now();out.audit=mesh::auditLinearVolumeBoundary(local,limits);out.auditSeconds=elapsed(auditStarted);
        need(!out.audit.cancelled,NativeCadMeshReason::Cancelled);need(!out.audit.budgetExceeded,NativeCadMeshReason::BudgetExceeded);
        need(!out.audit.allocationFailed,NativeCadMeshReason::AllocationFailed);need(out.audit.valid,NativeCadMeshReason::MeshingFailed);
        const auto qualityStarted=Clock::now();out.quality=algo::analyzeMixedMeshQuality(local);out.qualitySeconds=elapsed(qualityStarted);
        need(!out.quality.allocationFailed,NativeCadMeshReason::AllocationFailed);need(out.quality.valid,NativeCadMeshReason::MeshingFailed);
        need(out.quality.minimumQuality>=o.geometry.minimumElementQuality,NativeCadMeshReason::QualityRequirementNotMet);
        out.qualityWarning=out.quality.minimumQuality<o.geometry.warningElementQuality;
        work.tick();bodyReport.reason=NativeCadMeshReason::None;out.validatedParts=1;
        destination.swap(local);out.published=true;out.destinationUnchanged=false;out.reason=NativeCadMeshReason::None;
        extra.diagnostic="none";
    }catch(const Stop& stopped){out.reason=stopped.reason;if(std::string_view(extra.diagnostic)=="not_started"||std::string_view(extra.diagnostic)=="none")extra.diagnostic=nativeCadMeshReasonName(stopped.reason);}
     catch(const Standard_OutOfMemory&){out.reason=NativeCadMeshReason::AllocationFailed;extra.diagnostic="allocation_failed";}
     catch(const std::bad_alloc&){out.reason=NativeCadMeshReason::AllocationFailed;extra.diagnostic="allocation_failed";}
     catch(const Standard_Failure&){out.reason=NativeCadMeshReason::GeometryError;extra.diagnostic="experimental_replay_native_query_failed";}
     catch(...){out.reason=NativeCadMeshReason::InternalError;extra.diagnostic="experimental_replay_internal_error";}
    if(!out.published&&!out.bodies.empty())out.bodies.back().reason=out.reason;
    out.preparationSeconds=extra.sourceSeconds;
    out.validationWork=work.count;out.totalSeconds=elapsed(started);extra.totalSeconds=out.totalSeconds;
    return result;
}
} // namespace detail
NativeCadMeshOutcome meshNativeCad(const OcctModel& model,const NativeCadMeshOptions& o,mesh::Mesh& destination) noexcept {
    if (o.hex && (o.elements != algo::PrimitiveElements::HexDominant ||
                  o.assemblyPolicy != NativeCadAssemblyPolicy::ConformingDomain ||
                  o.separateMatchedBoxFaceContacts || o.separateMatchedNativeFaceContacts ||
                  o.separateLowerDimensionalContacts)) {
        NativeCadMeshOutcome invalid;
        invalid.reason = NativeCadMeshReason::UnsupportedControl;
        return invalid;
    }
    // A positive allowance too small for even a snapshot header is resource
    // exhaustion. Do not turn it into an invalid derived zero-sized snapshot.
    // Preserve historical Bounded request handling and observed cancellation.
    if(o.construction.resourcePolicy==CadResourcePolicy::Normal&&
       o.maximumPrimitiveWorkingBytes>0&&o.maximumPrimitiveWorkingBytes<8){
        NativeCadMeshOutcome limited;
        limited.reason=o.geometry.cancellation&&o.geometry.cancellation->load(std::memory_order_relaxed)?
            NativeCadMeshReason::Cancelled:NativeCadMeshReason::BudgetExceeded;
        return limited;
    }
    if(!o.hex&&!o.useAdvancingInteriorFront.has_value()){
        const auto automaticStarted=Clock::now();
        NativeCadMeshOutcome trial;
        NativeCadInitialFrontFallbackReport fallbackReport;
        NativeCadRouteResolutionReport resolution;
        Work selectionWork{o};
        const auto attachResolution=[&](NativeCadMeshOutcome& result){
            result.routeResolution=resolution;
            for(auto& body:result.bodies)body.routeResolution=resolution;
        };
        // No allocation may occur while returning a result after publication.
        static_assert(std::is_nothrow_move_constructible_v<NativeCadMeshOutcome>);
        const auto failedAutomatic=[&](NativeCadMeshReason reason){
            trial.published=false;trial.destinationUnchanged=true;trial.reason=reason;
            trial.initialFrontFallback=fallbackReport;
            if(trial.validationWork<selectionWork.count)trial.validationWork=selectionWork.count;
            trial.preparationSeconds=std::max(trial.preparationSeconds,resolution.preflightSeconds);
            attachResolution(trial);
            for(auto& body:trial.bodies){body.reason=reason;body.initialFrontFallback=fallbackReport;}
            trial.totalSeconds=elapsed(automaticStarted);
            return std::move(trial);
        };
        try {
            const auto solidCount=model.solids().size();
            bool enabled=o.advancingInteriorFrontEnabled(solidCount);
            // Normal independent parts retain AUTO until each conforming
            // child can inspect its own capabilities and mapped controls.
            // Bounded, conforming multi-body and explicit requests are unchanged.
            const bool deferToNormalParts=solidCount>1&&o.elements==algo::PrimitiveElements::Tet4&&
                o.construction.resourcePolicy==CadResourcePolicy::Normal&&
                o.assemblyPolicy==NativeCadAssemblyPolicy::IndependentParts;
            if((enabled||deferToNormalParts)&&o.maximumValidationWork!=o.geometry.maximumMeshingWork){
                // AUTO construction, source checks and final validation share
                // both original ceilings, including an independent wrapper's
                // own work. Preserve AUTO for the bounded child dispatch; equal
                // caps make this normalization re-entry happen at most once.
                auto bounded=o;
                const auto sharedWork=std::min(o.maximumValidationWork,o.geometry.maximumMeshingWork);
                bounded.maximumValidationWork=sharedWork;
                bounded.geometry.maximumMeshingWork=sharedWork;
                auto result=meshNativeCad(model,bounded,destination);
                result.totalSeconds=elapsed(automaticStarted);
                return result;
            }
            // A single independent part retains its wrapper/source audits. Its
            // conforming child resolves AUTO once. Normal multi-part requests
            // also defer; historical Bounded multi-part dispatch still resolves
            // false here. Every child's eligibility and controls remain active.
            // The wrapper changes the child policy to ConformingDomain, so
            // deferral cannot recurse back into the independent-part wrapper.
            const bool deferToSinglePart=enabled&&solidCount==1&&
                o.assemblyPolicy==NativeCadAssemblyPolicy::IndependentParts;
            if(!deferToSinglePart&&!deferToNormalParts){
                bool structured=false;
                if(enabled&&o.construction.resourcePolicy==CadResourcePolicy::Normal)
                    structured=structuredCapability(model,o,resolution,selectionWork);
                else resolution.reason=o.construction.resourcePolicy==CadResourcePolicy::Bounded?
                    "historical_bounded_dispatch":"automatic_legacy_dispatch";
                if(structured)enabled=false;
                if(!structured)resolution.candidate=enabled?"native_front":"legacy_dispatch";
                if(selectionWork.count)need(selectionWork.count<std::min(o.maximumValidationWork,o.geometry.maximumMeshingWork),
                                           NativeCadMeshReason::BudgetExceeded);
                auto resolved=o;resolved.useAdvancingInteriorFront=enabled;
                resolved.maximumValidationWork-=selectionWork.count;
                resolved.geometry.maximumMeshingWork-=selectionWork.count;
                const auto trialStarted=Clock::now();
                mesh::Mesh firstCandidate;
                trial=meshNativeCad(model,resolved,firstCandidate);
                const auto trialSeconds=elapsed(trialStarted);
                resolution.attempts[resolution.count++]={enabled?"native_front":"legacy_dispatch",
                    trial.reason,trial.published,trial.validationWork,trialSeconds};
                trial.destinationUnchanged=true;
                need(trial.validationWork<=resolved.maximumValidationWork&&
                     trial.validationWork<=resolved.geometry.maximumMeshingWork,NativeCadMeshReason::BudgetExceeded);
                trial.validationWork+=selectionWork.count;
                trial.preparationSeconds+=resolution.preflightSeconds;
                const bool sourceRefusal=trial.reason==NativeCadMeshReason::GeometryError||
                    trial.reason==NativeCadMeshReason::UnsupportedBody||
                    trial.reason==NativeCadMeshReason::RecognitionFailed||
                    trial.reason==NativeCadMeshReason::MeshingFailed;
                // The explicit provider experiment keeps the live constructor.
                // A declined/failed provider is not silently retried through a
                // different whole-method fallback which could ignore its caps.
                const bool beforeInitialStage=!o.allowNativeSourceFallback&&
                    !o.recoverBoundaryBeforeInteriorSites&&!trial.bodies.empty()&&
                    std::all_of(trial.bodies.begin(),trial.bodies.end(),[](const auto& body){
                        return body.initialFront.diagnostic&&
                            std::string_view(body.initialFront.diagnostic)=="not_attempted"&&
                            !body.sourceShell.nativeFallbackAttempted;
                    });
                if((structured||(enabled&&beforeInitialStage))&&!trial.published&&trial.destinationUnchanged&&sourceRefusal&&
                   trial.validationWork<o.maximumValidationWork&&trial.validationWork<o.geometry.maximumMeshingWork){
                    if(o.geometry.cancellation&&o.geometry.cancellation->load(std::memory_order_relaxed))
                        return failedAutomatic(NativeCadMeshReason::Cancelled);
                    if(!structured){
                        fallbackReport={true,trial.reason,trial.validationWork,trialSeconds,
                            trial.bodies.front().nativeSurfaceReason?trial.bodies.front().nativeSurfaceReason:"not_attempted"};
                        fallbackReport.volumeDiagnostic=trial.bodies.front().nativeVolumeReason?
                            trial.bodies.front().nativeVolumeReason:"not_attempted";
                        fallbackReport.sourceShell=trial.bodies.front().sourceShell;
                    }
                    auto legacy=o;legacy.useAdvancingInteriorFront=structured;
                    if(structured&&resolution.fallbackChordLimit)
                        legacy.maximumChordError=*resolution.fallbackChordLimit;
                    // Work::tick enforces the validation admission while some
                    // legacy constructors separately enforce the meshing cap.
                    // Give execution their shared remaining allowance, rather
                    // than discover a meshing-cap overrun after the retry.
                    const auto retryWork=std::min(o.maximumValidationWork-trial.validationWork,
                        o.geometry.maximumMeshingWork-trial.validationWork);
                    legacy.maximumValidationWork=retryWork;
                    legacy.geometry.maximumMeshingWork=retryWork;
                    // The retry publishes into a private destination. Cumulative
                    // budgets, counters and cancellation are checked before the
                    // caller's destination can be changed.
                    mesh::Mesh candidate;
                    const auto retryStarted=Clock::now();
                    auto retry=meshNativeCad(model,legacy,candidate);
                    resolution.attempts[resolution.count++]={structured?"native_front":"legacy_dispatch",
                        retry.reason,retry.published,retry.validationWork,elapsed(retryStarted)};
                    if(structured)for(auto& body:retry.bodies)body.sourceShell.requestedChordError=o.maximumChordError;
                    retry.destinationUnchanged=true;
                    retry.initialFrontFallback=fallbackReport;
                    for(auto& body:retry.bodies)body.initialFrontFallback=fallbackReport;
                    const bool withinBudget=retry.validationWork<=legacy.maximumValidationWork&&
                        retry.validationWork<=legacy.geometry.maximumMeshingWork;
                    if(!withinBudget){retry.published=false;retry.reason=NativeCadMeshReason::BudgetExceeded;}
                    if(trial.validationWork>UINT64_MAX-retry.validationWork){
                        retry.published=false;retry.reason=NativeCadMeshReason::InternalError;
                    }else retry.validationWork+=trial.validationWork;
                    if(!accumulateInitialFrontTrial(retry,trial)){
                        retry.published=false;retry.reason=NativeCadMeshReason::InternalError;
                    }
                    if(o.geometry.cancellation&&o.geometry.cancellation->load(std::memory_order_relaxed)){
                        retry.published=false;retry.reason=NativeCadMeshReason::Cancelled;
                    }
                    attachResolution(retry);
                    if(retry.published){destination.swap(candidate);retry.destinationUnchanged=false;}
                    else for(auto& body:retry.bodies)body.reason=retry.reason;
                    retry.totalSeconds=elapsed(automaticStarted);
                    return retry;
                }
                if(o.geometry.cancellation&&o.geometry.cancellation->load(std::memory_order_relaxed))
                    return failedAutomatic(NativeCadMeshReason::Cancelled);
                attachResolution(trial);
                if(trial.published){destination.swap(firstCandidate);trial.destinationUnchanged=false;}
                trial.totalSeconds=elapsed(automaticStarted);
                return trial;
            }
        }catch(const Stop& stopped){return failedAutomatic(stopped.reason);}
         catch(const Standard_OutOfMemory&){return failedAutomatic(NativeCadMeshReason::AllocationFailed);}
         catch(const std::bad_alloc&){return failedAutomatic(NativeCadMeshReason::AllocationFailed);}
         catch(...){return failedAutomatic(NativeCadMeshReason::InternalError);}
    }
    if(o.useAdaptiveTetRecovery&&o.reuseNativeQueries){
        const auto retained=detail::OcctQueryContext::maximumRetainedPayloadBytes(true);
        if(retained<=o.maximumPrimitiveWorkingBytes/8){
            try {
                auto remaining=o;
                remaining.maximumPrimitiveWorkingBytes-=retained;
                remaining.reuseNativeQueries=false;
                detail::OcctQueryContext queries(true,true);
                auto result=meshNativeCad(model,remaining,destination);
                const auto counters=queries.counters();
                result.nativeProjectionQueries=counters.surfaceProjectionQueries;
                result.nativeProjectionInitializations=counters.surfaceProjectionInitializations;
                result.nativeProjectionReuses=counters.surfaceProjectionReuses;
                result.nativeTrimmedProjectionQueries=counters.trimmedProjectionQueries;
                result.nativeTrimmedProjectionMemoHits=counters.trimmedProjectionMemoHits;
                return result;
            }catch(const std::bad_alloc&){NativeCadMeshOutcome result;result.reason=NativeCadMeshReason::AllocationFailed;return result;}
             catch(...){NativeCadMeshOutcome result;result.reason=NativeCadMeshReason::InternalError;return result;}
        }
    }
    detail::OcctStageObserverScope observe(o.stageObserver);
    detail::OcctStageTrace meshTrace("native_mesh");
    const bool spatialSizing=o.useSpatialSizing||!o.sizeBoxes.empty()||o.useAdvancingInteriorFront.value_or(false);
    if(o.maximumRecoveryRandomRetries>4||o.maximumEdgeRecoverySteinerCandidates>64||o.maximumRecoveryPatchStates>65536||o.curvaturePointsPerTurn>64||
       (o.construction.effort!=CadConstructionEffort::Legacy&&o.construction.effort!=CadConstructionEffort::Automatic&&o.construction.effort!=CadConstructionEffort::Thorough)||
       (o.construction.resourcePolicy!=CadResourcePolicy::Bounded&&o.construction.resourcePolicy!=CadResourcePolicy::Normal)||
       (o.recoveryMode!=NativeCadRecoveryMode::Standard&&o.recoveryMode!=NativeCadRecoveryMode::Advanced)||
       (o.assemblyPolicy!=NativeCadAssemblyPolicy::ConformingDomain&&o.assemblyPolicy!=NativeCadAssemblyPolicy::IndependentParts)){NativeCadMeshOutcome invalid;invalid.reason=NativeCadMeshReason::InvalidRequest;return invalid;}
    if(spatialSizing&&(!o.useNativeSurfaceFallback||
        o.assemblyPolicy!=NativeCadAssemblyPolicy::ConformingDomain||o.separateMatchedNativeFaceContacts)){
        NativeCadMeshOutcome unsupported;
        unsupported.reason=NativeCadMeshReason::UnsupportedControl;
        return unsupported;
    }
    if(o.assemblyPolicy==NativeCadAssemblyPolicy::IndependentParts){
        detail::OcctStageTrace attempt("independent_parts");
        auto result=detail::buildOcctIndependentParts(model,o,destination);
        if(result.bodies.size()==1)result.routeResolution=result.bodies.front().routeResolution;
        else if(!o.useAdvancingInteriorFront.has_value()&&o.elements==algo::PrimitiveElements::Tet4&&
                o.construction.resourcePolicy==CadResourcePolicy::Normal&&model.solids().size()>1){
            result.routeResolution.reason="automatic_independent_part_dispatch";
            result.routeResolution.candidate="independent_parts";
            // Per-child receipts remain authoritative. A global front Boolean
            // would incorrectly equate primitives with native front children.
        }
        attempt.finish(nativeCadMeshReasonName(result.reason));
        return result;
    }
    if(o.separateMatchedNativeFaceContacts) {
        const auto began=Clock::now();NativeCadMeshOutcome result;
        std::unique_ptr<detail::OcctQueryContext> queries;
        std::uint64_t spent=0;
        try {
            const auto limit=std::min(o.maximumValidationWork,o.geometry.maximumMeshingWork);
            need(limit>=4,NativeCadMeshReason::BudgetExceeded);
            need(!o.geometry.cancellation||!o.geometry.cancellation->load(std::memory_order_relaxed),NativeCadMeshReason::Cancelled);
            if(o.reuseNativeQueries){
                need(detail::OcctQueryContext::maximumRetainedPayloadBytes()<=o.maximumPrimitiveWorkingBytes,NativeCadMeshReason::BudgetExceeded);
                queries=std::make_unique<detail::OcctQueryContext>(true);
            }
            std::string before;
            const auto snapshotLimit=std::min<std::uint64_t>(64ULL*1024*1024,o.maximumPrimitiveWorkingBytes/8);
            auto sourceReason=detail::snapshotOcctContactSource(model,snapshotLimit,before);++spent;
            need(sourceReason==NativeCadMeshReason::None,sourceReason);
            auto legacy=o;legacy.separateMatchedNativeFaceContacts=false;legacy.reuseNativeQueries=false;
            legacy.maximumValidationWork=limit-spent;legacy.geometry.maximumMeshingWork=limit-spent;
            mesh::Mesh candidate;result=meshNativeCad(model,legacy,candidate);
            need(result.validationWork<=limit-spent,NativeCadMeshReason::BudgetExceeded);
            spent+=result.validationWork;
            std::string after;
            need(spent<limit,NativeCadMeshReason::BudgetExceeded);
            sourceReason=detail::snapshotOcctContactSource(model,snapshotLimit,after);++spent;
            need(sourceReason==NativeCadMeshReason::None,sourceReason);
            need(before==after,NativeCadMeshReason::InternalError);
            need(!o.geometry.cancellation||!o.geometry.cancellation->load(std::memory_order_relaxed),NativeCadMeshReason::Cancelled);
            if(result.published) {destination.swap(candidate);result.destinationUnchanged=false;}
            else if(result.reason==NativeCadMeshReason::UnresolvedBodyInterface) {
                auto remaining=o;remaining.reuseNativeQueries=false;
                remaining.maximumValidationWork=limit-spent;remaining.geometry.maximumMeshingWork=limit-spent;
                need(remaining.maximumValidationWork>0,NativeCadMeshReason::BudgetExceeded);
                const double preparation=result.preparationSeconds,generation=result.generationSeconds,validation=result.validationSeconds;
                // Preserve an already published legacy assembly. The explicit
                // native-kernel route can mesh proper face-contact components
                // together while retaining each isolated body's existing path.
                if(o.useNativeKernelAdmission) {
                    detail::OcctStageTrace attempt("contact_components");
                    result=detail::buildOcctContactComponents(model,remaining,candidate,&before);
                    attempt.finish(result.nativeContactDiagnostic);
                    need(result.validationWork<=limit-spent,NativeCadMeshReason::BudgetExceeded);
                    spent+=result.validationWork;
                    const bool notApplicable=result.reason==NativeCadMeshReason::UnsupportedBody&&
                        std::string_view(result.nativeContactDiagnostic)=="component_arrangement_not_applicable";
                    // A bounded advanced-strategy refusal must not suppress an
                    // established whole-assembly route. Cancellation, allocation,
                    // source/internal failures, material overlap and requested
                    // quality/size refusals remain terminal. The whole route still
                    // validates every original node, Tet centroid and interface.
                    const bool childRefused=!result.published&&
                        std::string_view(result.nativeContactDiagnostic)=="component_child_not_published"&&
                        (result.reason==NativeCadMeshReason::BudgetExceeded||
                         result.reason==NativeCadMeshReason::UnsupportedBody||
                         result.reason==NativeCadMeshReason::MeshingFailed||
                         result.reason==NativeCadMeshReason::GeometryError);
                    if(notApplicable||childRefused) {
                        const double componentPreparation=result.preparationSeconds;
                        const double componentGeneration=result.generationSeconds;
                        const double componentValidation=result.validationSeconds;
                        const double componentAudit=result.auditSeconds,componentQuality=result.qualitySeconds;
                        if(childRefused) {
                            need(result.destinationUnchanged,NativeCadMeshReason::InternalError);
                            need(spent<limit,NativeCadMeshReason::BudgetExceeded);
                            sourceReason=detail::snapshotOcctContactSource(model,snapshotLimit,after);++spent;
                            need(sourceReason==NativeCadMeshReason::None,sourceReason);
                            need(before==after,NativeCadMeshReason::InternalError);
                            need(!o.geometry.cancellation||!o.geometry.cancellation->load(std::memory_order_relaxed),NativeCadMeshReason::Cancelled);
                            remaining.useNativeKernelAdmission=false;
                        }
                        remaining.maximumValidationWork=limit-spent;
                        remaining.geometry.maximumMeshingWork=limit-spent;
                        need(remaining.maximumValidationWork>0,NativeCadMeshReason::BudgetExceeded);
                        detail::OcctStageTrace whole("contact_assembly");
                        result=detail::buildOcctContactAssembly(model,remaining,candidate,&before);
                        whole.finish(result.nativeContactDiagnostic);
                        need(result.validationWork<=limit-spent,NativeCadMeshReason::BudgetExceeded);
                        spent+=result.validationWork;
                        result.preparationSeconds+=componentPreparation;
                        result.generationSeconds+=componentGeneration;
                        result.validationSeconds+=componentValidation;
                        result.auditSeconds+=componentAudit;result.qualitySeconds+=componentQuality;
                    }
                } else {
                    detail::OcctStageTrace whole("contact_assembly");
                    result=detail::buildOcctContactAssembly(model,remaining,candidate,&before);
                    whole.finish(result.nativeContactDiagnostic);
                    need(result.validationWork<=limit-spent,NativeCadMeshReason::BudgetExceeded);
                    spent+=result.validationWork;
                }
                result.preparationSeconds+=preparation;result.generationSeconds+=generation;result.validationSeconds+=validation;
                if(result.published) {
                    need(spent<limit,NativeCadMeshReason::BudgetExceeded);
                    sourceReason=detail::snapshotOcctContactSource(model,snapshotLimit,after);++spent;
                    need(sourceReason==NativeCadMeshReason::None,sourceReason);
                    need(before==after,NativeCadMeshReason::InternalError);
                    need(!o.geometry.cancellation||!o.geometry.cancellation->load(std::memory_order_relaxed),NativeCadMeshReason::Cancelled);
                    destination.swap(candidate);
                }
            }
        }catch(const Stop& s){result.published=false;result.destinationUnchanged=true;result.reason=s.reason;}
         catch(const Standard_OutOfMemory&){result.published=false;result.destinationUnchanged=true;result.reason=NativeCadMeshReason::AllocationFailed;}
         catch(const std::bad_alloc&){result.published=false;result.destinationUnchanged=true;result.reason=NativeCadMeshReason::AllocationFailed;}
         catch(...){result.published=false;result.destinationUnchanged=true;result.reason=NativeCadMeshReason::InternalError;}
        if(queries){const auto c=queries->counters();result.nativeProjectionQueries=c.surfaceProjectionQueries;
            result.nativeProjectionInitializations=c.surfaceProjectionInitializations;result.nativeProjectionReuses=c.surfaceProjectionReuses;
            result.nativeTrimmedProjectionQueries=c.trimmedProjectionQueries;
            result.nativeTrimmedProjectionMemoHits=c.trimmedProjectionMemoHits;}
        result.validationWork=spent;result.totalSeconds=elapsed(began);return result;
    }
    NativeCadMeshOutcome out; const auto started=Clock::now();Work work{o};
    if(o.useAdvancingInteriorFront.has_value()){
        out.routeResolution.reason=*o.useAdvancingInteriorFront?"explicit_front_enabled":"explicit_legacy_dispatch";
        out.routeResolution.candidate=*o.useAdvancingInteriorFront?"native_front":"legacy_dispatch";
    }
    std::unique_ptr<detail::OcctQueryContext> queryContext;
    try {
        if(o.reuseNativeQueries){
            need(detail::OcctQueryContext::maximumRetainedPayloadBytes()<=o.maximumPrimitiveWorkingBytes,NativeCadMeshReason::BudgetExceeded);
            queryContext=std::make_unique<detail::OcctQueryContext>(true);
        }
        need(o.geometry.targetSize>0&&finite(o.geometry.targetSize)&&o.geometry.threads>=0&&o.geometry.threads<=1024&&
             finite(o.geometry.relativeRecognitionTolerance)&&o.geometry.relativeRecognitionTolerance>0&&o.geometry.relativeRecognitionTolerance<1e-3&&
             o.maximumRelativeVolumeError>0&&o.maximumRelativeVolumeError<1&&finite(o.maximumRelativeVolumeError)&&
             o.maximumChordError>=0&&finite(o.maximumChordError)&&o.minimumSize>=0&&o.minimumSize<=o.geometry.targetSize&&finite(o.minimumSize)&&
             o.maximumNativeValidationThreads>=1&&o.maximumNativeValidationThreads<=8&&
             finite(o.geometry.minimumElementQuality)&&o.geometry.minimumElementQuality>=0&&o.geometry.minimumElementQuality<=1&&
             finite(o.geometry.warningElementQuality)&&o.geometry.warningElementQuality>=0&&o.geometry.warningElementQuality<=1&&
             (o.elements==algo::PrimitiveElements::Tet4||o.elements==algo::PrimitiveElements::HexDominant),NativeCadMeshReason::InvalidRequest);
        auto solids=model.solids(); need(!solids.empty(),NativeCadMeshReason::InvalidRequest);
        const bool mappedAssembly = o.hex && o.hex->method == CadHexMethod::Mapped && solids.size() > 1;
        if (o.hex) {
            out.hex.emplace();
            out.hex->method = o.hex->method;
            out.hex->curved = o.hex->curved;
            need(solids.size() == 1 || mappedAssembly, NativeCadMeshReason::UnsupportedBody);
            validateHexRequest(o);
            need(!mappedAssembly || (o.hex->sourceFaceTag < 0 && o.hex->targetFaceTag < 0),
                 NativeCadMeshReason::UnsupportedControl);
        }
        need(!spatialSizing||solids.size()==1,NativeCadMeshReason::UnsupportedControl);
        work.tick(); mesh::Mesh local;
        detail::OcctBoxCertificateSession boxCertificates;
        auto* cachedBoxCertificates=(o.useAdaptiveTetRecovery || (mappedAssembly && solids.size() > 2)) ? &boxCertificates : nullptr;
        PhaseTimer preparationTimer(out.preparationSeconds);
        detail::OcctStageTrace preparing("assembly_preparation");
        std::set<int> controlledBodies;
        for(const auto& control:o.geometry.bodyControls)need(model.solid(control.solidTag)&&controlledBodies.insert(control.solidTag).second,NativeCadMeshReason::InvalidRequest);
        need(o.minimumSize==0||!o.faceSizes.empty()||spatialSizing,NativeCadMeshReason::UnsupportedControl);
        std::set<int> selected;
        for(const auto& control:o.faceSizes) {
            need(model.face(control.faceTag)&&control.size>0&&finite(control.size)&&control.growth>=1&&
                 finite(control.growth)&&finite(control.fineBand)&&control.fineBand>=0&&
                 finite(control.transitionDistance)&&control.transitionDistance>=0&&selected.insert(control.faceTag).second,NativeCadMeshReason::InvalidRequest);
            need(spatialSizing || (control.fineBand==0 && control.transitionDistance==0), NativeCadMeshReason::UnsupportedControl);
            if(spatialSizing) {
                const auto owners=model.faceOwners(control.faceTag);
                need(control.size<=o.geometry.targetSize&&owners.size()==1&&
                     owners.front().solidTag==solids.front()->tag(),NativeCadMeshReason::InvalidRequest);
            }
        }
        std::vector<std::pair<int,int>> separateContacts;
        std::map<std::pair<int,int>,double> boxFaceContacts;
        std::set<int> boxContactBodies;
        std::vector<BodyRange> bodyRanges;
        std::vector<detail::OcctBoxFaceContactOutcome> mappedContacts;
        std::optional<detail::OcctPadAssembly> turnedPads;
        std::map<int, const detail::OcctBoxGridSource*> imprintedBodies;
        std::array<std::vector<double>, 3> cuts;
        bool rotatedWholeFaces = false;
        if (mappedAssembly) {
            mappedContacts = prepareMappedContacts(model, solids, cachedBoxCertificates, *out.hex, turnedPads, work);
            const bool imprint = std::any_of(mappedContacts.begin(), mappedContacts.end(),
                [](const auto& contact) { return contact.footprint.needsImprint(); });
            rotatedWholeFaces = !imprint && !mappedContacts.front().footprint.frame.identity;
            if (!turnedPads && (imprint || rotatedWholeFaces)) {
                if (imprint) cuts = mappedContactCuts(mappedContacts, work);
                for (const auto& contact : mappedContacts) {
                    imprintedBodies.try_emplace(contact.firstBodyTag, &contact.gridSources[0]);
                    imprintedBodies.try_emplace(contact.secondBodyTag, &contact.gridSources[1]);
                }
            }
        }
        std::optional<algo::Hex27AnnularMap> annularElevation;
        for(std::size_t i=1;!mappedAssembly && i<solids.size();++i) for(std::size_t j=0;j<i;++j) {
            work.tick();
            const std::pair<int,int> pair{solids[j]->tag(),solids[i]->tag()};
            Vec3 a,b,c,d;solids[i]->bbox(a,b);solids[j]->bbox(c,d);
            if(a.x>d.x||c.x>b.x||a.y>d.y||c.y>b.y||a.z>d.z||c.z>b.z)continue;
            BRepExtrema_DistShapeShape distance(detail::OcctModelAccess::solid(model,solids[i]->tag()),detail::OcctModelAccess::solid(model,solids[j]->tag()));
            need(distance.IsDone(),NativeCadMeshReason::UnresolvedBodyInterface);
            if(distance.Value()>1e-7)continue;
            need(o.separateLowerDimensionalContacts||o.separateMatchedBoxFaceContacts,NativeCadMeshReason::UnresolvedBodyInterface);
            // A contact policy is explicit: preserve distinct nodes/boundaries.
            // OCCT's non-destructive common must contain no material or faces.
            BRepAlgoAPI_Common common;NCollection_List<TopoDS_Shape> arguments,tools;
            arguments.Append(detail::OcctModelAccess::solid(model,solids[i]->tag()));
            tools.Append(detail::OcctModelAccess::solid(model,solids[j]->tag()));
            common.SetArguments(arguments);common.SetTools(tools);common.SetNonDestructive(true);common.Build();work.tick();
            need(common.IsDone(),NativeCadMeshReason::UnresolvedBodyInterface);
            need(!TopExp_Explorer(common.Shape(),TopAbs_SOLID).More(),NativeCadMeshReason::UnresolvedBodyInterface);
            // Solid Common alone discards even coincident face contacts.
            // Intersect compounds of the boundary faces to distinguish them.
            BRep_Builder builder;TopoDS_Compound af,bf;builder.MakeCompound(af);builder.MakeCompound(bf);
            for(TopExp_Explorer f(arguments.First(),TopAbs_FACE);f.More();f.Next()){work.tick();builder.Add(af,f.Current());}
            for(TopExp_Explorer f(tools.First(),TopAbs_FACE);f.More();f.Next()){work.tick();builder.Add(bf,f.Current());}
            BRepAlgoAPI_Common skinCommon;NCollection_List<TopoDS_Shape> skinsA,skinsB;skinsA.Append(af);skinsB.Append(bf);
            skinCommon.SetArguments(skinsA);skinCommon.SetTools(skinsB);skinCommon.SetNonDestructive(true);skinCommon.Build();work.tick();
            need(skinCommon.IsDone(),NativeCadMeshReason::UnresolvedBodyInterface);
            if(TopExp_Explorer(common.Shape(),TopAbs_FACE).More()||TopExp_Explorer(skinCommon.Shape(),TopAbs_FACE).More()){
                need(o.separateMatchedBoxFaceContacts,NativeCadMeshReason::UnresolvedBodyInterface);
                auto contactOptions = boxContactOptions(o,work,cachedBoxCertificates);
                const auto admission = detail::admitOcctBoxFaceContact(model, pair.first, pair.second, contactOptions);
                work.tick(admission.workUsed);checkBoxContactFailure(admission.reason);
                need(admission.admitted&&admission.sourceImmutabilityVerified,NativeCadMeshReason::UnresolvedBodyInterface);
                boxFaceContacts.emplace(pair,admission.nativeSkinArea);
                boxContactBodies.insert(pair.first);boxContactBodies.insert(pair.second);
            }else need(o.separateLowerDimensionalContacts,NativeCadMeshReason::UnresolvedBodyInterface);
            separateContacts.push_back(pair);
        }
        preparationTimer.finish();preparing.finish();
        std::optional<detail::OcctPadGridOutcome> padGrid;
        if (turnedPads) {
            PhaseTimer generating(out.generationSeconds);
            padGrid = detail::meshOcctPadGrid(turnedPads->frame, turnedPads->bodies, mappedContacts,
                                              o, o.maximumValidationWork - work.count);
            work.tick(padGrid->workUsed);
            need(padGrid->reason == NativeCadMeshReason::None, padGrid->reason);
            need(padGrid->bodies.size() == solids.size(), NativeCadMeshReason::InternalError);
        }
        for(auto solid:solids) {
            work.tick(); out.bodies.emplace_back(); auto& report=out.bodies.back(); report.solidTag=solid->tag();report.cadVolume=model.volume(solid->tag());
            report.routeResolution=out.routeResolution;
            PhaseTimer recognizing(out.preparationSeconds);View view(model,solid);
            need(view.fs.size()+view.es.size()+view.vs.size()<=o.geometry.maximumAnalysisWork,NativeCadMeshReason::BudgetExceeded);
            Recognition r;NativeCadMeshReason recognitionReason=NativeCadMeshReason::None;
            if(!spatialSizing) try{r=recognize(model,view,o,
                o.construction.resourcePolicy==CadResourcePolicy::Normal?&work:nullptr);}catch(const Stop& stopped){
                if(!o.useNativeSurfaceFallback||(stopped.reason!=NativeCadMeshReason::UnsupportedBody&&stopped.reason!=NativeCadMeshReason::RecognitionFailed))throw;
                recognitionReason=stopped.reason;
            }
            if (o.hex) {
                need(recognitionReason == NativeCadMeshReason::None &&
                     (o.hex->method == CadHexMethod::Mapped ? !r.analytic :
                      (!r.analytic || r.shape.kind == algo::PrimitiveKind::Tube || hollowElbow(r.shape))),
                     NativeCadMeshReason::UnsupportedBody);
                need(!hollowElbow(r.shape) || !o.hex->quadratic, NativeCadMeshReason::UnsupportedControl);
            }
            mesh::Mesh body;bool nativeSurface=false,originalFacetCentersCertified=false;
            recognizing.finish();
            std::vector<algo::GeometryBodyControl> controls;
            for(const auto& control:o.geometry.bodyControls)if(control.solidTag==solid->tag())controls.push_back(control);
            std::vector<CadFaceSizeControl> faceControls;
            for(const auto& control:o.faceSizes){const auto owners=model.faceOwners(control.faceTag);
                if(std::any_of(owners.begin(),owners.end(),[&](auto owner){return owner.solidTag==solid->tag();}))faceControls.push_back(control);}
            const bool earlierContact=std::any_of(separateContacts.begin(),separateContacts.end(),[&](const auto& contact){
                const int other=contact.first==solid->tag()?contact.second:contact.second==solid->tag()?contact.first:-1;
                return other>0&&std::any_of(bodyRanges.begin(),bodyRanges.end(),[other](const auto& range){return range.tag==other;});});
            if(earlierContact&&r.analytic&&r.shape.kind==algo::PrimitiveKind::Cylinder&&
               o.useNativeSurfaceFallback&&o.elements==algo::PrimitiveElements::Tet4&&controls.empty()&&faceControls.empty()&&
               !o.geometry.spatialField&&o.geometry.strategy==algo::GeometryStrategy::Auto&&
               o.geometry.maximumElementSizeRatio==0&&o.geometry.warningElementSizeRatio==0){
                PhaseTimer generating(out.generationSeconds);
                nativeSurface=nativeContactCylinder(model,view,local,o,body,report,work);
                if(r.faces.contains(2))report.startFaceTag=r.faces.at(2);if(r.faces.contains(3))report.endFaceTag=r.faces.at(3);
            }
            const auto source = imprintedBodies.find(solid->tag());
            if (padGrid || source != imprintedBodies.end()) {
                PhaseTimer generating(out.generationSeconds);
                if (padGrid) {
                    const auto index = out.bodies.size() - 1;
                    need(turnedPads->bodies[index].bodyTag == solid->tag(), NativeCadMeshReason::InternalError);
                    body.swap(padGrid->bodies[index]);
                } else {
                    std::optional<BoxMapping> mapping;
                    if (rotatedWholeFaces) {
                        mapping = boxMapping(*source->second, model);
                        report.startFaceTag = mapping->sourceFace;
                        report.endFaceTag = mapping->targetFace;
                    }
                    const auto divisions = meshImprintedBox(*source->second, cuts, mapping, body, work);
                    if (out.bodies.size() == 1) out.hex->actualDivisions = divisions;
                    else for (unsigned axis = 0; axis < 3; ++axis)
                        if (divisions[axis] != out.hex->actualDivisions[axis]) out.hex->actualDivisions[axis] = 0;
                }
                const auto quality = algo::analyzeMixedMeshQuality(body);
                need(!quality.allocationFailed, NativeCadMeshReason::AllocationFailed);
                need(quality.valid, NativeCadMeshReason::MeshingFailed);
                report.meshVolume = quality.totalVolume;
                report.route = rotatedWholeFaces ? "mapped_hex" : "mapped_hex_imprinted";
                nativeSurface = true;
            }
            if(nativeSurface) {
                // This body already has original native classifications and a
                // certified boundary; final global contact/audit gates follow.
            } else if(!r.analytic) {
                need(spatialSizing||faceControls.empty(),NativeCadMeshReason::UnsupportedControl);
                auto geometry=o.geometry;geometry.bodyControls=controls;
                if(geometry.bodyControls.empty()) {
                    algo::GeometryBodyControl control;control.solidTag=solid->tag();
                    control.elements=o.elements==algo::PrimitiveElements::Tet4?algo::GeometryElements::Tet4:algo::GeometryElements::Native;
                    if (o.hex) {
                        const auto& h = *o.hex;
                        const bool sweep = h.method == CadHexMethod::Swept;
                        if (sweep)
                            need(!h.curved && !h.divisions[0] && !h.divisions[1] &&
                                 h.endToStartRatios[0] == 1 && h.endToStartRatios[1] == 1,
                                 NativeCadMeshReason::UnsupportedControl);
                        control.strategy = sweep ? algo::GeometryStrategy::LinearPrismSweep :
                                                   algo::GeometryStrategy::MappedHex8;
                        control.quadrangulateSweepCap = sweep;
                        control.sourceFaceTag = h.sourceFaceTag;
                        control.layers = h.divisions[2];
                        control.endToStartLayerWidthRatio = h.endToStartRatios[2];
                        control.maximumAdjacentLayerRatio = h.maximumAdjacentRatio;
                        if (!sweep) control.mapped = algo::GeometryMappedControl{
                            h.targetFaceTag, {h.divisions[0], h.divisions[1]},
                            {h.endToStartRatios[0], h.endToStartRatios[1]}};
                    }
                    geometry.bodyControls.push_back(control);
                }
                report.route="planar_core";const auto generating=Clock::now();
                if(!spatialSizing&&recognitionReason==NativeCadMeshReason::None){
                    report.planarAttempted=true;
                    report.planar=algo::meshGeometryModel(view,geometry,body);
                }
                out.generationSeconds+=elapsed(generating);
                if(!report.planar.published) {
                    if(report.planar.reason==algo::GeometryReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                    if(report.planar.reason==algo::GeometryReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                    if(report.planar.reason==algo::GeometryReason::QualityRequirementNotMet)throw Stop{NativeCadMeshReason::QualityRequirementNotMet};
                    if(report.planar.reason==algo::GeometryReason::SizeRequirementNotMet)throw Stop{NativeCadMeshReason::SizeRequirementNotMet};
                    if(report.planar.reason==algo::GeometryReason::AnalysisBudget||report.planar.reason==algo::GeometryReason::MeshingBudget||report.planar.reason==algo::GeometryReason::OutputBudget)throw Stop{NativeCadMeshReason::BudgetExceeded};
                }
                if (o.hex) {
                    need(report.planar.published && report.planar.analysis.bodies.size() == 1,
                         NativeCadMeshReason::UnsupportedControl);
                    const auto& mapped = report.planar.analysis.bodies.front();
                    report.startFaceTag = mapped.sourceFaceTag;
                    report.endFaceTag = mapped.targetFaceTag;
                    const bool swept = o.hex->method == CadHexMethod::Swept;
                    need(o.hex->targetFaceTag < 0 || o.hex->targetFaceTag == mapped.targetFaceTag,
                         NativeCadMeshReason::UnsupportedControl);
                    if (!mappedAssembly) {
                        out.hex->sourceFaceTag = mapped.sourceFaceTag;
                        out.hex->targetFaceTag = mapped.targetFaceTag;
                        out.hex->actualDivisions = swept ? std::array<std::uint32_t, 3>{0, 0, mapped.layers} : mapped.mappedDivisions;
                    } else if (out.bodies.size() == 1) {
                        out.hex->actualDivisions = mapped.mappedDivisions;
                    } else {
                        for (std::size_t axis = 0; axis < mapped.mappedDivisions.size(); ++axis)
                            if (out.hex->actualDivisions[axis] != mapped.mappedDivisions[axis])
                                out.hex->actualDivisions[axis] = 0;
                    }
                    report.route = swept ? "planar_swept_hex" : "mapped_hex";
                }
                if(!report.planar.published&&o.useNativeSurfaceFallback){
                    need(controls.empty()&&!o.geometry.spatialField&&o.geometry.strategy==algo::GeometryStrategy::Auto&&
                         o.elements==algo::PrimitiveElements::Tet4&&o.geometry.maximumElementSizeRatio==0&&o.geometry.warningElementSizeRatio==0,
                         NativeCadMeshReason::UnsupportedControl);
                    using detail::OcctFrontSurface;
                    const bool liveRecovery=o.useLiveMaterialRecovery||o.useLocalDelaunayRefinement;
                    const auto recoverFront=[&](std::uint64_t maximumWork,std::uint64_t earlyConstraintWork,
                                                OcctFrontSurface surfaceMode=OcctFrontSurface::Standard,
                                                bool liveMaterialTrial=false){
                        const bool spaceSurface=surfaceMode!=OcctFrontSurface::Standard;
                        const auto priorVolumeReason=report.nativeVolumeReason;
                        const auto recovered=detail::buildOcctFrontVolume(model,solid->tag(),o,
                            maximumWork,body,earlyConstraintWork,surfaceMode,liveMaterialTrial);
                        report.sourceShell=recovered.sourceShell;
                        report.materialClassification=recovered.materialClassification;
                        need(accumulateSourceMismatchPriority(report.sourceMismatchPriority,recovered.sourceMismatchPriority),
                            NativeCadMeshReason::BudgetExceeded);
                        report.initialTopologyQuality=recovered.initialTopologyQuality;
                        // Preserve completed stage evidence before tick observes
                        // cancellation. A stopped call must not erase the work
                        // performed inside the private volume attempt.
                        report.initialFront=recovered.initialFront;
                        report.constraintRecovery=recovered.constraintRecovery;
                        report.recoveryRegions=recovered.regionRecovery;
                        report.nativeVolumeReason=recovered.diagnostic;
                        report.surfaceSpacing=std::move(recovered.surfaceSpacing);
                        report.interiorFrontDiagnostic=recovered.interiorFrontDiagnostic;
                        report.interiorFrontNodes=recovered.interiorFrontNodes;
                        report.interiorFrontCandidates=recovered.interiorFrontCandidates;
                        report.interiorFrontWork=recovered.interiorFrontWork;
                        report.interiorFrontQueries=recovered.interiorFrontQueries;
                        report.interiorFrontRemainingOversized=recovered.interiorFrontRemainingOversized;
                        report.interiorFrontActivations=recovered.interiorFrontActivations;
                        report.interiorVoidActivations=recovered.interiorVoidActivations;
                        report.interiorFrontAdvances=recovered.interiorFrontAdvances;
                        report.interiorSpacingRejects=recovered.interiorSpacingRejects;
                        report.interiorShapeRejects=recovered.interiorShapeRejects;
                        report.interiorCavityRejects=recovered.interiorCavityRejects;
                        report.interiorValidityRejects=recovered.interiorValidityRejects;
                        report.interiorNativeRejects=recovered.interiorNativeRejects;
                        report.interiorFrontSeconds=recovered.interiorFrontSeconds;
                        report.surfaceAttempts+=recovered.sourceShell.count;
                        report.nativeSurfaceWork+=recovered.surfaceWork;
                        report.nativeVolumeWork+=recovered.workUsed-recovered.surfaceWork;
                        report.nativeSurfaceSeconds+=recovered.surfaceSeconds;report.nativeVolumeSeconds+=recovered.volumeSeconds;
                        report.nativeCandidateQueries+=recovered.nativeQueries;
                        report.nativeCandidateRayAdmissions+=recovered.nativeRayAdmissions;
                        report.liveMaterialInitialRejects+=recovered.liveMaterialInitialRejects;
                        report.liveMaterialRemainingRejects+=recovered.liveMaterialRemainingRejects;
                        report.liveMaterialPatches+=recovered.liveMaterialPatches;
                        report.localDelaunayUsedGlobalFallback|=recovered.localDelaunayUsedGlobalFallback;
                        // Retain committed private source changes even when tick observes cancellation.
                        report.recoverySourceFacetNodes+=recovered.sourceFacetNodes;
                        if(recovered.sourceShell.accepted)report.surfaceTriangles=recovered.surfaceTriangles;
                        work.tick(recovered.workUsed);
                        if(recovered.reason==NativeCadMeshReason::Cancelled||recovered.reason==NativeCadMeshReason::AllocationFailed||recovered.reason==NativeCadMeshReason::InternalError)throw Stop{recovered.reason};
                        if(earlyConstraintWork&&!recovered.published){
                            // A continuing bounded probe must not replace the
                            // star refusal used to choose the next recovery
                            // family. Stops above retain the actual probe receipt.
                            report.nativeVolumeReason=priorVolumeReason;
                            return false;
                        }
                        if((spaceSurface||o.recoveryMode==NativeCadRecoveryMode::Advanced)&&recovered.surfaceDiagnostic){
                            report.nativeSurfaceReason=recovered.surfaceDiagnostic;
                            report.surfaceTriangles=recovered.surfaceTriangles;
                            report.surfaceChordErrorLimit=recovered.chord;
                            report.maximumBoundaryNodeError=recovered.maximumNodeError;
                            report.maximumBoundarySampleError=recovered.maximumFacetError;
                            report.rebuiltSurfaceCharts=recovered.rebuiltSurfaceCharts;
                        }
                        report.recoveryRemovedInteriorNodes+=recovered.removedInteriorNodes;report.recoveryRemovedIncidentCells+=recovered.removedIncidentCells;report.recoveryRemovedCentroidCells+=recovered.removedCentroidCells;report.recoveryRandomRetries+=recovered.randomRetries;report.recoveryRandomCandidateProposals+=recovered.randomCandidateProposals;
                        report.recoveryMergedComponents+=recovered.mergedComponents;report.recoverySourceBlockedCandidates+=recovered.sourceBlockedCandidates;report.recoveryOtherComponentBlockedCandidates+=recovered.otherComponentBlockedCandidates;
                        if(recovered.published){report.route=spatialSizing?"native_spatial_sizing":!spaceSurface?
                                (recovered.liveMaterialPatches?"native_plc_live_material":"native_plc_cavity"):
                                surfaceMode==OcctFrontSurface::Curvature?"native_curvature_surface":
                                surfaceMode==OcctFrontSurface::RegularQuality?"native_frontal_quality":
                                surfaceMode==OcctFrontSurface::Regular?"native_frontal_surface":"native_spaced_surface";
                            if(recovered.initialFront.work||recovered.interiorFrontWork){
                                report.volumeSizingApplied=true;
                                report.volumeSizingDiagnostic="sized_interior_construction";
                            }
                            report.localDelaunaySupportNodes=recovered.localDelaunaySupportNodes;
                            report.localDelaunayRefinementNodes=recovered.localDelaunayRefinementNodes;
                            report.localDelaunayQualityEdits=recovered.localDelaunayQualityEdits;
                            originalFacetCentersCertified=recovered.originalFacetCentersCertified;
                            report.nativeSurfaceReason="none";
                            report.meshVolume=recovered.meshVolume;report.surfaceChordErrorLimit=recovered.chord;
                            report.surfaceTriangles=recovered.surfaceTriangles;
                            report.surfaceDeflection=spaceSurface?0.:recovered.chord*.4;
                            report.maximumBoundaryNodeError=recovered.maximumNodeError;report.maximumBoundarySampleError=recovered.maximumFacetError;
                            report.nativeCentroidThreads=recovered.nativeValidation.threadsUsed;report.nativeCentroidsChecked=recovered.nativeValidation.nativeQueries+recovered.nativeValidation.strictAdmissionReuses+recovered.nativeValidation.trimmedRayAdmissions;
                            report.nativeFinalRayAdmissions=recovered.nativeValidation.trimmedRayAdmissions;
                            report.nativeCentroidExactReuses=recovered.nativeValidation.strictAdmissionReuses;
                            report.nativeCentroidReferenceQueries=recovered.nativeValidation.originalReferenceQueries;report.nativeCentroidGeometryPairs=recovered.nativeValidation.copiedGeometryValuePairs;report.nativeCentroidSourceGuard=recovered.nativeValidation.sourceModelUnmodified;
                            report.centroidOutsideDistanceLimit=o.allowCentroidsWithinChordTolerance?recovered.chord:0;
                            report.centroidsWithinChordTolerance=recovered.nativeValidation.pointsWithinDistanceBand;
                            report.nativeCentroidDistanceQueries=recovered.nativeValidation.nativeDistanceQueries;
                            report.maximumOutsideCentroidDistance=recovered.nativeValidation.maximumOutsideDistance;
                            report.nativeChordSamplesChecked=recovered.chordSampleValidation.nativeQueries;
                            report.chordSamplesWithinTolerance=recovered.chordSampleValidation.pointsWithinDistanceBand;
                            report.maximumOutsideChordSampleDistance=recovered.chordSampleValidation.maximumOutsideDistance;
                            report.boundaryEmbeddingCertified=true;
                        }else if(spatialSizing||recovered.reason==NativeCadMeshReason::BudgetExceeded)throw Stop{recovered.reason};
                        return recovered.published;
                    };
                    PhaseTimer fallback(out.generationSeconds);
                    if(spatialSizing) {
                        const auto remaining=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                        nativeSurface=recoverFront(remaining,0,OcctFrontSurface::SpatialSizing,
                            liveRecovery&&!o.allowCentroidsWithinChordTolerance);
                    } else {
                    nativeSurface=nativeStarFallback(model,view,o,body,report,work);
                    const bool improveRegularQuality=o.regularMeshQualityEnabled();
                    const bool regularFront=o.useRegularSurfaceFront||improveRegularQuality;
                    if(!nativeSurface&&(o.improveNativeSurfaceSpacing||regularFront)&&solids.size()==1&&model.faceUses(solid->tag()).size()<=32){
                        const auto trySurface=[&](OcctFrontSurface mode,const char* name){
                            const auto remaining=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                            const auto trialWork=std::min<std::uint64_t>(10'000'000,remaining/5);
                            const auto constraintWork=std::min<std::uint64_t>(4'000'000,trialWork/2);
                            if(!constraintWork)return false;
                            detail::OcctStageTrace trial(name,solid->tag());
                            const bool accepted=recoverFront(trialWork,constraintWork,mode);
                            trial.finish(accepted?"accepted":"fallback");
                            return accepted;
                        };
                        if(improveRegularQuality)
                            nativeSurface=trySurface(OcctFrontSurface::RegularQuality,"regular_quality_trial");
                        if(!nativeSurface&&regularFront)
                            nativeSurface=trySurface(OcctFrontSurface::Regular,"regular_surface_trial");
                        if(!nativeSurface)
                            nativeSurface=trySurface(OcctFrontSurface::Spaced,"spaced_surface_trial");
                    }
                    const bool splineTrial=!nativeSurface&&o.useAdaptiveTetRecovery&&solids.size()==1&&
                        o.useNativePartitionFallback&&o.geometry.minimumElementQuality==0&&
                        std::string_view(report.nativeVolumeReason)=="no-strict-star-kernel-found"&&hasSplineRichBoundary(model,view);
                    if(!nativeSurface&&o.curvaturePointsPerTurn&&solids.size()==1&&
                       model.faceUses(solid->tag()).size()<=128&&o.recoveryMode==NativeCadRecoveryMode::Advanced){
                        const auto remaining=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                        const auto trialWork=std::min<std::uint64_t>(80'000'000,remaining/3);
                        const auto constraintWork=std::min<std::uint64_t>(45'000'000,trialWork*2/3);
                        if(constraintWork){
                            detail::OcctStageTrace trial("curvature_surface_trial",solid->tag());
                            const bool live=liveRecovery&&!o.allowCentroidsWithinChordTolerance;
                            nativeSurface=recoverFront(trialWork,constraintWork,OcctFrontSurface::Curvature,live);
                            trial.finish(nativeSurface?"accepted":"fallback");
                        }
                    }
                    if(!nativeSurface&&liveRecovery&&solids.size()==1&&
                       o.recoveryMode==NativeCadRecoveryMode::Advanced&&!o.allowCentroidsWithinChordTolerance){
                        const auto remaining=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                        const auto trialWork=std::min<std::uint64_t>(80'000'000,remaining/3);
                        const auto constraintWork=std::min<std::uint64_t>(45'000'000,trialWork*2/3);
                        if(constraintWork){
                            detail::OcctStageTrace trial("live_material_trial",solid->tag());
                            nativeSurface=recoverFront(trialWork,constraintWork,OcctFrontSurface::Standard,true);
                            trial.finish(nativeSurface?"accepted":"fallback");
                        }
                    }
                    if(!nativeSurface&&splineTrial)
                        nativeSurface=nativePartitionFallback(model,view,o,body,report,work,NativePartitionPass::ChordTrial);
                    // Keep the established successful coarse partition before
                    // new sweep recognition, so earlier meshes retain their
                    // coordinates/connectivity. Failed work remains charged.
                    if(!nativeSurface&&o.useNativePartitionFallback)
                        nativeSurface=nativePartitionFallback(model,view,o,body,report,work,NativePartitionPass::Midplanes);
                    if(!nativeSurface&&(o.useNativePartitionFallback||o.useNativeKernelAdmission)){
                        detail::OcctNativeSweepOptions sweep;
                        const auto capWorkCeiling=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork);
                        sweep.maximumWork=work.count<capWorkCeiling?capWorkCeiling-work.count:0;
                        sweep.maximumLayerThickness=o.geometry.targetSize;
                        sweep.maximumNodes=o.geometry.maximumNodes;sweep.maximumCells=o.geometry.maximumCells;
                        sweep.maximumOutputBytes=o.geometry.maximumOutputBytes;sweep.maximumWorkingBytes=o.maximumPrimitiveWorkingBytes;
                        sweep.maximumSnapshotBytes=std::min<std::uint64_t>(64ULL*1024*1024,o.maximumPrimitiveWorkingBytes/8);
                        sweep.maximumRelativeVolumeError=o.maximumRelativeVolumeError;
                        sweep.minimumQuality=o.geometry.minimumElementQuality;sweep.warningQuality=o.geometry.warningElementQuality;
                        sweep.cancellation=o.geometry.cancellation;sweep.auditLimits.maximumTemporaryBytes=o.geometry.maximumAuditTemporaryBytes;
                        sweep.auditLimits.maximumFaceUses=o.geometry.maximumAuditFaceUses;sweep.auditLimits.cancellation=o.geometry.cancellation;
                        sweep.boundary.linearDeflection=report.surfaceDeflection;
                        sweep.boundary.maximumChordError=report.surfaceChordErrorLimit;
                        sweep.boundary.maximumNodes=o.geometry.maximumNodes;sweep.boundary.maximumTriangles=o.geometry.maximumCells/2;
                        sweep.boundary.maximumOutputBytes=o.geometry.maximumOutputBytes;sweep.boundary.maximumWork=sweep.maximumWork;
                        sweep.boundary.cancellation=o.geometry.cancellation;
                        const auto historicalConstruction=sweep.boundary.construction;
                        if(o.construction.resourcePolicy==CadResourcePolicy::Normal&&solids.size()==1&&
                           controls.empty()&&faceControls.empty()&&o.sizeBoxes.empty()&&!o.geometry.spatialField){
                            sweep.maximumCapSize=o.geometry.targetSize;
                            sweep.boundary.construction=o.construction;
                        }
                        report.nativeCapRequestedSize=sweep.maximumCapSize;
                        const auto tryCap=[&](){
                            detail::OcctStageTrace trial(sweep.maximumCapSize>0?"sized_cap_sweep":"cap_sweep",solid->tag());
                            const auto result=detail::buildOcctNativeSweepVolume(model,solid->tag(),sweep,body);
                            trial.finish(result.diagnostic);
                            if(!report.nativeCapSizingAttempts)report.nativeCapSizingDiagnostic=result.diagnostic;
                            ++report.nativeCapSizingAttempts;
                            report.nativeCapSizingWork+=result.workUsed;
                            report.nativeCapSizingSeconds+=result.totalSeconds;
                            report.nativeSurfaceWork+=result.surfaceWork;
                            report.nativeVolumeWork+=result.workUsed-result.surfaceWork;
                            report.nativeSurfaceSeconds+=result.surfaceSeconds;
                            report.nativeVolumeSeconds+=result.totalSeconds-result.surfaceSeconds;
                            work.tick(result.workUsed);
                            return result;
                        };
                        auto swept=tryCap();
                        // A sized source is a separate bounded trial. Keep the
                        // established validated cap route if it refuses, and
                        // charge both complete attempts to the same request.
                        if(!swept.published&&sweep.maximumCapSize>0&&
                           swept.reason!=detail::OcctNativeSweepReason::Cancelled&&
                           swept.reason!=detail::OcctNativeSweepReason::AllocationFailed&&
                           swept.reason!=detail::OcctNativeSweepReason::SourceMutation&&
                           swept.reason!=detail::OcctNativeSweepReason::InternalError&&
                           swept.reason!=detail::OcctNativeSweepReason::InvalidRequest&&
                           swept.reason!=detail::OcctNativeSweepReason::KernelFailure&&
                           work.count<capWorkCeiling){
                            sweep.maximumCapSize=0;
                            sweep.boundary.construction=historicalConstruction;
                            sweep.maximumWork=capWorkCeiling-work.count;
                            sweep.boundary.maximumWork=sweep.maximumWork;
                            swept=tryCap();
                        }
                        report.nativeCapSizingApplied=swept.published&&sweep.maximumCapSize>0;
                        report.nativeCapNodes=swept.capNodes;report.nativeCapTriangles=swept.capTriangles;
                        report.nativeCapMaximumEdgeLength=swept.maximumCapEdgeLength;
                        if(swept.reason==detail::OcctNativeSweepReason::InternalError)throw Stop{NativeCadMeshReason::InternalError};
                        if(swept.reason==detail::OcctNativeSweepReason::InvalidRequest)throw Stop{NativeCadMeshReason::InvalidRequest};
                        if(swept.reason==detail::OcctNativeSweepReason::KernelFailure)throw Stop{NativeCadMeshReason::MeshingFailed};
                        if(swept.reason==detail::OcctNativeSweepReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                        if(swept.reason==detail::OcctNativeSweepReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                        if(swept.reason==detail::OcctNativeSweepReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
                        if(swept.reason==detail::OcctNativeSweepReason::QualityRequirement)throw Stop{NativeCadMeshReason::QualityRequirementNotMet};
                        if(swept.reason==detail::OcctNativeSweepReason::SourceMutation)throw Stop{NativeCadMeshReason::InternalError};
                        if(swept.published){nativeSurface=true;report.route="native_cap_sweep";
                            report.nativeVolumeReason=swept.diagnostic;report.cadVolume=swept.cadVolume;report.meshVolume=swept.meshVolume;
                            report.startFaceTag=swept.baseCapTag;report.endFaceTag=swept.targetCapTag;
                            report.maximumBoundaryNodeError=swept.maximumBoundaryNodeError;report.maximumBoundarySampleError=swept.maximumBoundarySampleError;
                            report.boundaryEmbeddingCertified=swept.exteriorCertificate.certified;
                        }
                        if(!nativeSurface){
                            detail::OcctPairedShellOptions paired;
                            static_cast<detail::OcctNativeSweepOptions&>(paired)=sweep;
                            paired.maximumWork=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                            paired.boundary.maximumWork=paired.maximumWork;
                            paired.boundary.linearDeflection=paired.boundary.maximumChordError*.4;
                            paired.maximumNativeValidationThreads=o.maximumNativeValidationThreads;
                            detail::OcctStageTrace shellTrace("paired_shell",solid->tag());
                            const auto shell=detail::buildOcctPairedShellVolume(model,solid->tag(),paired,body);
                            shellTrace.finish(shell.diagnostic);
                            work.tick(shell.workUsed);
                            if(shell.reason==detail::OcctPairedShellReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                            if(shell.reason==detail::OcctPairedShellReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                            if(shell.reason==detail::OcctPairedShellReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
                            if(shell.reason==detail::OcctPairedShellReason::QualityRequirement)throw Stop{NativeCadMeshReason::QualityRequirementNotMet};
                            if(shell.reason==detail::OcctPairedShellReason::SourceMutation)throw Stop{NativeCadMeshReason::InternalError};
                            if(shell.published){nativeSurface=true;report.route="native_paired_shell";
                                report.nativeVolumeReason=shell.diagnostic;report.cadVolume=shell.cadVolume;report.meshVolume=shell.meshVolume;
                                report.surfaceDeflection=paired.boundary.linearDeflection;
                                report.surfaceTriangles=shell.cells-shell.quality.volumeCells;
                                report.startFaceTag=shell.baseCapTag;report.endFaceTag=shell.targetCapTag;
                                report.maximumBoundaryNodeError=shell.maximumBoundaryNodeError;report.maximumBoundarySampleError=shell.maximumBoundarySampleError;
                                report.nativeSurfaceWork+=shell.surfaceWork;report.nativeVolumeWork+=shell.workUsed-shell.surfaceWork;
                                report.nativeSurfaceSeconds+=shell.surfaceSeconds;report.nativeVolumeSeconds+=shell.totalSeconds-shell.surfaceSeconds;
                                report.boundaryEmbeddingCertified=shell.exteriorCertificate.certified;
                            }
                        }
                        if(!nativeSurface&&o.useLongitudinalRecovery)
                            nativeSurface=nativeLongitudinalFallback(model,view,o,body,report,work);
                        // When a single body's coarse partition still lacks a star kernel,
                        // try direct constraint recovery before the costly partition series.
                        // Charge its work even if the existing strategies need to continue.
                        const bool coarseKernelRefusal=!report.partitionAttemptReports.empty()&&
                            std::string_view(report.partitionAttemptReports.back().diagnostic)=="no-strict-star-kernel-found";
                        const bool preferFixedGrid=!nativeSurface&&o.useAdaptiveTetRecovery&&solids.size()==1&&
                            o.useNativePartitionFallback&&o.geometry.minimumElementQuality==0&&coarseKernelRefusal&&
                            hasSplineRichBoundary(model,view);
                        if(!nativeSurface&&!preferFixedGrid&&o.useNativePartitionFallback&&solids.size()==1&&
                           o.recoveryMode==NativeCadRecoveryMode::Advanced&&
                           o.geometry.minimumElementQuality==0&&coarseKernelRefusal){
                            const auto remaining=std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count);
                            const auto trialWork=std::min<std::uint64_t>(70'000'000,remaining/4);
                            const auto constraintWork=std::min<std::uint64_t>(45'000'000,trialWork*2/3);
                            if(constraintWork)nativeSurface=recoverFront(trialWork,constraintWork);
                        }
                        if(!nativeSurface&&o.useNativePartitionFallback){
                            try{nativeSurface=nativePartitionFallback(model,view,o,body,report,work,NativePartitionPass::Full,preferFixedGrid);}
                            catch(const Stop& failure){
                                if(failure.reason!=NativeCadMeshReason::BudgetExceeded||work.count>=o.maximumValidationWork)throw;
                            }
                        }
                    }
                    if(!nativeSurface&&(o.useNativePartitionFallback||o.useNativeKernelAdmission||
                                       o.recoveryMode==NativeCadRecoveryMode::Advanced)){
                        nativeSurface=recoverFront(std::min(o.geometry.maximumMeshingWork,o.maximumValidationWork-work.count),0);
                    }
                    }
                }
                need(report.planar.published||nativeSurface,recognitionReason==NativeCadMeshReason::None?NativeCadMeshReason::MeshingFailed:recognitionReason);
                if(!nativeSurface){
                    if(report.planar.qualityAssessed)report.meshVolume=report.planar.quality.totalVolume;
                    else{const auto quality=algo::analyzeMixedMeshQuality(body);need(!quality.allocationFailed,NativeCadMeshReason::AllocationFailed);
                        need(quality.valid,NativeCadMeshReason::MeshingFailed);report.meshVolume=quality.totalVolume;}
                }
            } else {
                need(controls.empty()&&!o.geometry.spatialField&&o.geometry.strategy==algo::GeometryStrategy::Auto&&
                     o.geometry.maximumElementSizeRatio==0&&o.geometry.warningElementSizeRatio==0,
                     NativeCadMeshReason::UnsupportedControl);
                report.route=algo::primitiveKindName(r.shape.kind);
                if(r.faces.contains(2))report.startFaceTag=r.faces.at(2);if(r.faces.contains(3))report.endFaceTag=r.faces.at(3);
                algo::PrimitiveMeshingOptions po;po.targetSize=o.geometry.targetSize;po.elements=o.elements;
                po.maximumChordError=o.maximumChordError;po.maximumRelativeVolumeError=o.maximumRelativeVolumeError;
                po.minimumQuality=o.geometry.minimumElementQuality;po.threads=o.geometry.threads;
                po.warningQuality=o.geometry.warningElementQuality;
                po.maximumNodes=std::min(o.geometry.maximumNodes,o.geometry.maximumMeshingWork);
                po.maximumCells=std::min(o.geometry.maximumCells,o.geometry.maximumMeshingWork);
                po.maximumOutputBytes=o.geometry.maximumOutputBytes;
                po.maximumWorkingBytes=o.maximumPrimitiveWorkingBytes;
                po.maximumProfileSlabWork=o.geometry.maximumMeshingWork;
                po.profileLimits.maximumBytes=o.geometry.maximumProfileWorkingBytes;
                po.auditLimits.maximumTemporaryBytes=o.geometry.maximumAuditTemporaryBytes;po.auditLimits.maximumFaceUses=o.geometry.maximumAuditFaceUses;
                po.cancellation=o.geometry.cancellation;po.auditLimits.cancellation=o.geometry.cancellation;
                std::vector<double> annularAxialPositions;
                if (o.hex) {
                    annularAxialPositions = configureAnnularHex(r, o, po, *out.hex);
                    po.axialPositions = annularAxialPositions;
                    report.route = "swept_hex";
                    report.startFaceTag = out.hex->sourceFaceTag;
                    report.endFaceTag = out.hex->targetFaceTag;
                }
                sizing::CappedSizeOutcome profile;
                if(!faceControls.empty()) {
                    PhaseTimer planning(out.preparationSeconds);
                    need(r.shape.kind==algo::PrimitiveKind::Cylinder||r.shape.kind==algo::PrimitiveKind::Tube,NativeCadMeshReason::UnsupportedControl);
                    sizing::CappedSizeSpecification spec;spec.length=r.shape.height;spec.globalSize=po.targetSize;spec.minimumSize=o.minimumSize;spec.cancellation=po.cancellation;
                    spec.maximumBytes=o.geometry.maximumProfileWorkingBytes;spec.maximumWork=o.geometry.maximumMeshingWork;
                    for(const auto& control:faceControls) {
                        need(control.faceTag==report.startFaceTag||control.faceTag==report.endFaceTag,NativeCadMeshReason::UnsupportedControl);
                        const double z=control.faceTag==report.startFaceTag?0:r.shape.height;
                        spec.controls.push_back({z,z,control.size,control.growth});
                    }
                    if(!spec.controls.empty()) {profile=sizing::compileCappedSizeProfile(spec);
                        if(profile.reason==sizing::ProfileReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
                        if(profile.reason==sizing::ProfileReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                        if(profile.reason==sizing::ProfileReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                        need(profile.compiled,NativeCadMeshReason::UnsupportedControl);
                        po.sizeProfile=&profile.profile;po.profileStrategy=r.shape.kind==algo::PrimitiveKind::Cylinder?algo::PrimitiveProfileStrategy::Volume:algo::PrimitiveProfileStrategy::Sweep;}
                }
                const bool optimize=o.optimizeProfileInterior&&po.profileStrategy==algo::PrimitiveProfileStrategy::Volume;
                if(optimize)po.minimumQuality=0; // Strict acceptance follows bounded improvement.
                const auto generating=Clock::now();report.primitive=algo::meshPrimitive(r.shape,po,body);
                out.generationSeconds+=elapsed(generating);
                if(!report.primitive.published) {
                    if(report.primitive.reason==algo::PrimitiveReason::Cancelled)throw Stop{NativeCadMeshReason::Cancelled};
                    if(report.primitive.reason==algo::PrimitiveReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                    if(report.primitive.reason==algo::PrimitiveReason::QualityRequirement)throw Stop{NativeCadMeshReason::QualityRequirementNotMet};
                    if(report.primitive.reason==algo::PrimitiveReason::GeometryTolerance)throw Stop{NativeCadMeshReason::GeometryError};
                    if(report.primitive.reason==algo::PrimitiveReason::OutputBudget||report.primitive.reason==algo::PrimitiveReason::WorkingBudget)throw Stop{NativeCadMeshReason::BudgetExceeded};
                    throw Stop{NativeCadMeshReason::MeshingFailed};
                }
                report.meshVolume=report.primitive.meshVolume;
                if (o.hex)
                    out.hex->actualDivisions = {report.primitive.radialLayers,
                        report.primitive.circumferentialSegments, report.primitive.sweepLayers};
                if (o.hex && o.hex->curved)
                    annularElevation = algo::Hex27AnnularMap{
                        r.shape.origin, r.shape.axis, r.shape.innerRadius, r.shape.radius,
                        r.shape.height, report.primitive.circumferentialSegments,
                        o.maximumChordError > 0 ? o.maximumChordError : .0025 * r.shape.radius};
                if(optimize) {
                    PhaseTimer improving(out.qualitySeconds);report.optimizationAttempted=true;
                    algo::MixedMeshOptimizationRequest request;
                    request.maximumIterations=4;
                    request.maximumNodeTrials=std::min(o.maximumQualityNodeTrials,o.maximumValidationWork-work.count);
                    report.optimization=algo::optimizeMixedMeshQuality(body,request);
                    work.tick(report.optimization.nodeTrials);
                    if(report.optimization.reason==algo::MixedMeshOptimizationReason::AllocationFailed)throw Stop{NativeCadMeshReason::AllocationFailed};
                    if(report.optimization.reason==algo::MixedMeshOptimizationReason::BudgetExceeded)throw Stop{NativeCadMeshReason::BudgetExceeded};
                    need(report.optimization.completed,NativeCadMeshReason::MeshingFailed);
                    need(report.optimization.after.minimumQuality>=o.geometry.minimumElementQuality,NativeCadMeshReason::QualityRequirementNotMet);
                    report.meshVolume=report.optimization.after.totalVolume;
                    for(Index i=0;i<body.nodeCount();++i)if(body.nodeClass(i).dim==3){work.tick();need(solid->isInside(body.node(i)),NativeCadMeshReason::GeometryError);}
                }
            }
            if(boxContactBodies.contains(solid->tag())){
                PhaseTimer evaluating(out.validationSeconds);
                const auto evaluated=detail::evaluateOcctBoxContactCorners(model,solid->tag(),
                    boxContactOptions(o,work,cachedBoxCertificates),body);
                work.tick(evaluated.workUsed);report.boxContactWork=evaluated.workUsed;
                checkBoxContactFailure(evaluated.reason);
                need(evaluated.published&&evaluated.sourceImmutabilityVerified,NativeCadMeshReason::UnresolvedBodyInterface);
                report.boxContactVerticesEvaluated=evaluated.evaluatedVertices;
                report.boxContactMaximumEndpointCorrection=evaluated.maximumEndpointCorrection;
                report.meshVolume=evaluated.meshVolume;
                report.maximumBoundaryNodeError=std::max(report.maximumBoundaryNodeError,evaluated.maximumBoundaryNodeError);
                report.maximumBoundarySampleError=std::max(report.maximumBoundarySampleError,evaluated.maximumBoundarySampleError);
            }
            const auto nodes=static_cast<std::uint64_t>(body.nodeCount()), cells=static_cast<std::uint64_t>(body.cellCount());
            need(nodes<=o.geometry.maximumMeshingWork&&cells<=o.geometry.maximumMeshingWork-nodes,NativeCadMeshReason::BudgetExceeded);
            report.relativeVolumeError=std::abs(report.meshVolume-report.cadVolume)/report.cadVolume;
            need(report.relativeVolumeError<=o.maximumRelativeVolumeError,NativeCadMeshReason::GeometryError);
            PhaseTimer validating(out.validationSeconds);detail::OcctStageTrace validation("cad_validation",solid->tag());const auto bodyBegin=local.cellCount();append(model,view,r,body,local,report,work,nativeSurface,originalFacetCentersCertified);
            bodyRanges.push_back({solid->tag(),bodyBegin,local.cellCount()});
            const double chord=nativeSurface?report.surfaceChordErrorLimit:
                r.analytic?report.primitive.chordErrorBound:0;
            report.effectiveMaximumChordError=nativeSurface?report.surfaceChordErrorLimit:
                r.analytic?(o.maximumChordError>0?o.maximumChordError:.0025*r.shape.radius):0;
            report.chordErrorPolicy=nativeSurface?"native_source_chord":
                r.analytic?(o.maximumChordError>0?"explicit":"primitive_radius_default"):"planar_geometry";
            need(report.maximumBoundarySampleError<=std::max(chord*1.01,1e-7),NativeCadMeshReason::GeometryError);
            validating.finish();report.reason=NativeCadMeshReason::None;
        }
        {PhaseTimer contacts(out.validationSeconds);detail::OcctStageTrace contactValidation("contact_validation");
            for(const auto [a,b]:separateContacts){
                const auto ar=std::find_if(bodyRanges.begin(),bodyRanges.end(),[a](auto r){return r.tag==a;});
                const auto br=std::find_if(bodyRanges.begin(),bodyRanges.end(),[b](auto r){return r.tag==b;});
                need(ar!=bodyRanges.end()&&br!=bodyRanges.end(),NativeCadMeshReason::InternalError);
                const auto at=contactTree(local,*ar,work),bt=contactTree(local,*br,work);
                const auto contact=boxFaceContacts.find({a,b});
                if(contact==boxFaceContacts.end())auditSeparateContact(at,0,bt,0,work,out.contactTrianglePairs);
                else {
                    need(at.triangles.size()+bt.triangles.size()<=o.maximumPrimitiveWorkingBytes/4,NativeCadMeshReason::BudgetExceeded);
                    std::vector<bool> matchedA(at.triangles.size()),matchedB(bt.triangles.size());
                    double area=0;std::uint64_t matched=0;
                    auditSeparateContact(at,0,bt,0,work,out.contactTrianglePairs,&matchedA,&matchedB,&area,&matched);
                    need(matched>0&&finite(area)&&std::abs(area-contact->second)<=contact->second*1e-10,NativeCadMeshReason::UnresolvedBodyInterface);
                    ++out.separateBoxFaceContactPairs;out.matchedBoxFaceTriangles+=matched;
                }
                ++out.separateContactPairs;
            }
        }
        if (mappedAssembly) {
            PhaseTimer validating(out.validationSeconds);
            joinMappedHexInterfaces(local, bodyRanges, mappedContacts, turnedPads ? &*turnedPads : nullptr, *out.hex, work);
        }
        mesh::LinearVolumeAuditLimits limits;limits.maximumTemporaryBytes=o.geometry.maximumAuditTemporaryBytes;limits.maximumFaceUses=o.geometry.maximumAuditFaceUses;limits.cancellation=o.geometry.cancellation;
        const auto auditing=Clock::now();out.audit=mesh::auditLinearVolumeBoundary(local,limits);out.auditSeconds=elapsed(auditing);
        need(!out.audit.cancelled,NativeCadMeshReason::Cancelled);need(!out.audit.budgetExceeded,NativeCadMeshReason::BudgetExceeded);need(!out.audit.allocationFailed,NativeCadMeshReason::AllocationFailed);
        need(out.audit.valid,NativeCadMeshReason::MeshingFailed);
        const auto assessing=Clock::now();out.quality=algo::analyzeMixedMeshQuality(local);out.qualitySeconds+=elapsed(assessing);
        need(!out.quality.allocationFailed,NativeCadMeshReason::AllocationFailed);need(out.quality.valid,NativeCadMeshReason::MeshingFailed);
        need(out.quality.minimumQuality>=o.geometry.minimumElementQuality,NativeCadMeshReason::QualityRequirementNotMet);
        out.qualityWarning=out.quality.minimumQuality<o.geometry.warningElementQuality;
        if (o.hex && o.hex->quadratic) {
            PhaseTimer generating(out.generationSeconds);
            detail::OcctStageTrace elevation("hex27_elevation");
            algo::Hex27Limits promotion;
            promotion.maximumNodes = o.geometry.maximumNodes;
            promotion.maximumCells = o.geometry.maximumCells;
            promotion.maximumOutputBytes = o.geometry.maximumOutputBytes;
            promotion.maximumWorkingBytes = o.maximumPrimitiveWorkingBytes;
            promotion.maximumCertificateBoxes = std::min(o.geometry.maximumMeshingWork,
                                                          o.maximumValidationWork - work.count);
            promotion.audit = limits;
            promotion.annulus = annularElevation;
            mesh::Mesh quadratic;
            out.hex->elevation = algo::elevateHex27(local, promotion, quadratic);
            auto& elevated = *out.hex->elevation;
            elevation.finish(algo::hex27ReasonName(elevated.reason));
            work.tick(elevated.certificateBoxes);
            need(elevated.published, hexElevationFailure(elevated.reason));
            generating.finish();
            if (annularElevation) {
                PhaseTimer validating(out.validationSeconds);
                detail::OcctStageTrace cadChecking("hex27_cad_validation");
                auto& report = out.bodies.front();
                const double relative = std::abs(elevated.volume - report.cadVolume) / report.cadVolume;
                need(finite(relative) && relative <= o.maximumRelativeVolumeError,
                     NativeCadMeshReason::GeometryError);
                elevated.maximumCadSampleError = curvedHexBoundaryError(
                    model, quadratic, annularElevation->maximumCadError, work);
                report.meshVolume = elevated.volume;
                report.relativeVolumeError = relative;
                cadChecking.finish("none");
            }
            quadratic.swap(local);
        }
        work.tick(); out.validationWork=work.count;destination.swap(local);out.published=true;out.destinationUnchanged=false;out.reason=NativeCadMeshReason::None;
    } catch(const Stop& s){out.reason=s.reason;}catch(const Standard_OutOfMemory&){out.reason=NativeCadMeshReason::AllocationFailed;}catch(const std::bad_alloc&){out.reason=NativeCadMeshReason::AllocationFailed;}catch(...){out.reason=NativeCadMeshReason::InternalError;}
    if(!out.published&&!out.bodies.empty())out.bodies.back().reason=out.reason;
    if(queryContext){const auto queries=queryContext->counters();
        out.nativeProjectionQueries=queries.surfaceProjectionQueries;
        out.nativeProjectionInitializations=queries.surfaceProjectionInitializations;
        out.nativeProjectionReuses=queries.surfaceProjectionReuses;
        out.nativeTrimmedProjectionQueries=queries.trimmedProjectionQueries;
        out.nativeTrimmedProjectionMemoHits=queries.trimmedProjectionMemoHits;}
    out.validationWork=work.count;out.totalSeconds=elapsed(started);return out;
}
const char* nativeCadMeshReasonName(NativeCadMeshReason r) noexcept {
    constexpr const char* names[]={"none","invalid_request","unsupported_body","unresolved_body_interface","unsupported_control","recognition_failed","meshing_failed","geometry_error","budget_exceeded","cancelled","allocation_failed","internal_error","quality_requirement_not_met","size_requirement_not_met"};
    const auto i=static_cast<std::size_t>(r);return i<std::size(names)?names[i]:"unknown";
}
} // namespace paacs::geo
