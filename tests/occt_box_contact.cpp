// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "OcctBoxContact.hpp"
#include "OcctModelInternal.hpp"
#include "OcctPadContact.hpp"
#include "paacs/algo/GeometryMesher.hpp"
#include "paacs/geometry/OcctMesher.hpp"
#include "paacs/sdk/MeshArchive.hpp"
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax2.hxx>
#include <gp_Trsf.hxx>
#include <algorithm>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace paacs;
namespace {
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
std::string snapshot(const geo::OcctModel& model) {
    std::ostringstream stream;
    BRepTools::Write(geo::detail::OcctModelAccess::shape(model), stream);
    return stream.str();
}
std::vector<std::uint8_t> bytes(const mesh::Mesh& value) {
    std::vector<std::uint8_t> out;
    require(sdk::serializeMeshArchive(value, out).completed, "mesh witness serializes");
    return out;
}
bool same(Vec3 a, Vec3 b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
bool sameTopology(const mesh::Mesh& a, const mesh::Mesh& b) {
    if (a.nodeCount() != b.nodeCount() || a.cellCount() != b.cellCount()) return false;
    for (Index i = 0; i < a.nodeCount(); ++i) if (a.nodeClass(i) != b.nodeClass(i)) return false;
    for (Index i = 0; i < a.cellCount(); ++i) {
        if (a.cell(i).type != b.cell(i).type || a.cell(i).onEntity != b.cell(i).onEntity) return false;
        for (int j = 0; j < mesh::nodesPerCell(a.cell(i).type); ++j) if (a.cellNodes(i)[j] != b.cellNodes(i)[j]) return false;
    }
    return true;
}
geo::NativeCadImportOutcome pair(Vec3 at, const TopoDS_Shape& first = BRepPrimAPI_MakeBox(1,1,1).Shape()) {
    TopoDS_Compound compound;
    BRep_Builder builder;
    builder.MakeCompound(compound);
    builder.Add(compound, first);
    builder.Add(compound, BRepPrimAPI_MakeBox(gp_Pnt(at.x,at.y,at.z),1,1,1).Shape());
    return geo::detail::OcctModelAccess::fromShape(compound);
}
geo::NativeCadImportOutcome padPair(int normal, bool padFirst, bool below,
                                    double padX, double padY, double padLength) {
    // Rotate the box dimensions exactly into each Cartesian orientation.
    auto box = [normal](std::array<double,3> corner, std::array<double,3> span) {
        const int a = (2 - normal + 3) % 3;
        return BRepPrimAPI_MakeBox(gp_Pnt(corner[a], corner[(a+1)%3], corner[(a+2)%3]),
                                  span[a], span[(a+1)%3], span[(a+2)%3]).Shape();
    };
    const auto plate = box({-3.,-2.,0.}, {6.,4.,1.});
    const auto pad = box({padX,padY,below ? -1. : 1.}, {padLength,1.,1.});
    TopoDS_Compound compound;
    BRep_Builder builder;
    builder.MakeCompound(compound);
    builder.Add(compound, padFirst ? pad : plate);
    builder.Add(compound, padFirst ? plate : pad);
    return geo::detail::OcctModelAccess::fromShape(compound);
}
void checkTurnedCapDirections() {
    const auto plate = BRepPrimAPI_MakeBox(6., 4., 1.).Shape();
    for (double tilt : {0., 1e-12}) {
        const gp_Dir normal(0., -std::sin(tilt), std::cos(tilt));
        const gp_Dir x(.8, .6*std::cos(tilt), .6*std::sin(tilt));
        const auto pad = BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(2., 1., 1.), normal, x), 2., 1., 1.).Shape();
        TopoDS_Compound assembly;
        BRep_Builder builder;
        builder.MakeCompound(assembly);
        builder.Add(assembly, plate);
        builder.Add(assembly, pad);
        const auto imported = geo::detail::OcctModelAccess::fromShape(assembly);
        require(imported.imported(), "turned pad CAD import");
        for (int first : {1, 2}) {
            const auto outcome = geo::detail::admitOcctPadContact(*imported.model, first, 3-first, {});
            const auto& contact = outcome.contact;
            require(contact.sourceImmutabilityVerified, "turned-pad certificate preserves source");
            if (tilt == 0.) {
                require(contact.admitted && std::abs(contact.nativeSkinArea-2.) < 1e-11,
                        "parallel turned cap admits in either body order");
            } else {
                require(!contact.admitted && contact.reason == geo::detail::OcctBoxContactReason::UnsupportedBody,
                        "a tilted cap cannot bond in either body order");
            }
        }
    }
}
void checkTwoTurnedPads() {
    using namespace geo::detail;
    const gp_Dir normal(0., 0., 1.);
    const auto plate = BRepPrimAPI_MakeBox(10., 5., 1.).Shape();
    const auto pad = BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(2., 2., 1.), normal, gp_Dir(12., -5., 0.)),
                                        2., 1., .75).Shape();
    const auto withSecondPad = [&](double x, double y, double z) {
        BRep_Builder builder;
        TopoDS_Compound assembly;
        builder.MakeCompound(assembly);
        builder.Add(assembly, plate);
        builder.Add(assembly, pad);
        builder.Add(assembly, BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(x, y, z), normal, gp_Dir(4., 3., 0.)),
                                                  2., 1., .5).Shape());
        return OcctModelAccess::fromShape(assembly);
    };
    const auto model = withSecondPad(8.8, 1., 1.);
    require(model.imported(), "two turned pads import");
    const auto source = snapshot(*model.model);
    std::vector<int> tags{1, 2, 3};
    do {
        const auto assembly = admitOcctPadAssembly(*model.model, tags, {});
        require(assembly.reason == OcctBoxContactReason::None && assembly.sourceImmutabilityVerified &&
                assembly.bodies.size() == 3 && assembly.contacts.size() == 2, "two contacts in every input order");
        for (unsigned i = 0; i < 3; ++i)
            require(assembly.bodies[i].bodyTag == tags[i], "three-body certificate preserves input order");
        std::set<int> confirmed;
        for (const auto& patch : assembly.contacts) {
            const auto& c = patch.contact;
            require(c.admitted && c.sourceImmutabilityVerified && (c.firstBodyTag == 1 || c.secondBodyTag == 1),
                    "each pad contact involves the plate");
            const int other = c.firstBodyTag == 1 ? c.secondBodyTag : c.firstBodyTag;
            const double expectedArea = other == 2 ? 2. : 11./6.;
            require(std::abs(c.nativeSkinArea - expectedArea) < 1e-11 &&
                    std::abs(c.footprint.area - expectedArea) < 1e-11, "independent native and clipped pad areas");
            confirmed.insert(other);
        }
        require(confirmed == std::set{2, 3} && snapshot(*model.model) == source, "both pad identities retained");
    } while (std::next_permutation(tags.begin(), tags.end()));

    // The first pad's rightmost corner coincides with the second pad's
    // leftmost corner. Their uprights meet but cannot form separate pads.
    const auto touching = withSecondPad(2.+29./13.+.6, 2.+2./13.-.8, 1.);
    require(touching.imported(), "touching turned pads import");
    const auto refused = admitOcctPadAssembly(*touching.model, tags, {});
    require(refused.reason != OcctBoxContactReason::None && refused.contacts.empty() &&
            refused.sourceImmutabilityVerified, "coincident pad uprights must be refused");
    // Place the second pad's corner just outside the first pad's oblique
    // long edge. Their world bounding boxes overlap in every direction.
    const double offset = 1. + 1e-9;
    const auto clear = withSecondPad(2.+(.3*12.+offset*5.)/13., 2.+(-.3*5.+offset*12.)/13., 1.);
    require(clear.imported(), "obliquely separated pads import");
    const auto separated = admitOcctPadAssembly(*clear.model, tags, {});
    require(separated.reason == OcctBoxContactReason::None && separated.contacts.size() == 2,
            "strict oblique clearance distinguishes separated pad footprints");
    const auto intersecting = withSecondPad(3., 2., 1.);
    require(intersecting.imported(), "intersecting turned pads import");
    const auto overlap = admitOcctPadAssembly(*intersecting.model, tags, {});
    require(overlap.reason == OcctBoxContactReason::MaterialOverlap && overlap.contacts.empty() &&
            overlap.measurements && overlap.measurements->overlapVolume > 0., "measure overlap between pads");
}
struct View final : geo::Model {
    const geo::OcctModel& model; const geo::GSolid* body;
    std::vector<const geo::GFace*> fs; std::vector<const geo::GEdge*> es; std::vector<const geo::GVertex*> vs;
    View(const geo::OcctModel& m, int tag) : model(m), body(m.solid(tag)) {
        std::set<int> edges, vertices;
        for (int face : body->boundaryFaceTags()) {
            fs.push_back(m.face(face));
            for (const auto& loop:m.boundaryUses(face)) for (const auto& use:loop.edges) {
                edges.insert(use.edgeTag); vertices.insert(use.startVertexTag); vertices.insert(use.endVertexTag);
            }
        }
        for (int edge:edges) es.push_back(m.edge(edge));
        for (int vertex:vertices) vs.push_back(m.vertex(vertex));
    }
    std::vector<const geo::GVertex*> vertices() const override { return vs; }
    std::vector<const geo::GEdge*> edges() const override { return es; }
    std::vector<const geo::GFace*> faces() const override { return fs; }
    std::vector<const geo::GSolid*> solids() const override { return {body}; }
    const geo::GVertex* vertex(int tag) const override { return model.vertex(tag); }
    const geo::GEdge* edge(int tag) const override { return model.edge(tag); }
    const geo::GFace* face(int tag) const override { return model.face(tag); }
    const geo::GSolid* solid(int tag) const override { return model.solid(tag); }
};
mesh::Mesh coarse(const geo::OcctModel& model, int tag, double h = 5) {
    View view(model, tag);
    algo::GeometryMeshingOptions options;
    options.targetSize = h;
    options.bodyControls.push_back({});
    options.bodyControls.back().solidTag = tag;
    options.bodyControls.back().elements = algo::GeometryElements::Tet4;
    mesh::Mesh result;
    require(algo::meshGeometryModel(view, options, result).published, "actual planar-core box meshing");
    return result;
}
}
int main() {
    try {
        using namespace geo::detail;
        checkTurnedCapDirections();
        checkTwoTurnedPads();
        auto full = pair({1,0,0});
        require(full.imported(), "full face native import");
        const auto sourceBefore = snapshot(*full.model);
        OcctBoxContactOptions options;
        const auto admitted = admitOcctBoxFaceContact(*full.model,1,2,options);
        require(admitted.admitted && admitted.reason == OcctBoxContactReason::None && admitted.sourceImmutabilityVerified &&
                std::abs(admitted.nativeSkinArea-1)<1e-12 && admitted.expectedFullFaceArea==1,
                "complete native full-face contact admitted");
        auto body = coarse(*full.model,1);
        auto original = body;
        body.setNode(0,body.node(0)+Vec3{1e-15,0,0});
        const auto evaluated = evaluateOcctBoxContactCorners(*full.model,1,options,body);
        require(evaluated.published && !evaluated.destinationUnchanged && evaluated.sourceImmutabilityVerified &&
                evaluated.evaluatedVertices==8 && evaluated.nativeInclusionSamples==14 && evaluated.audit.valid && evaluated.quality.valid &&
                evaluated.maximumEndpointCorrection>0 && sameTopology(original,body),
                "owned native endpoint evaluation preserves all topology and classes");
        for (Index i=0;i<body.nodeCount();++i)
            require(same(body.node(i),full.model->vertex(body.nodeClass(i).tag)->position()), "all coordinates exact original native vertex evaluations");
        require(snapshot(*full.model)==sourceBefore, "native source remains byte identical");

        geo::NativeCadMeshOptions mapped;
        mapped.elements = algo::PrimitiveElements::HexDominant;
        mapped.hex.emplace();
        mapped.hex->divisions = {2, 2, 2};
        mesh::Mesh joined;
        const auto mappedPair = geo::meshNativeCad(*full.model, mapped, joined);
        require(mappedPair.published, geo::nativeCadMeshReasonName(mappedPair.reason));
        require(mappedPair.hex && mappedPair.hex->interfaceQuads == 4 &&
                mappedPair.hex->interfaceFaceTags[0] >= 0 && mappedPair.hex->interfaceFaceTags[1] >= 0 &&
                joined.nodeCount() == 45 && joined.countCells(mesh::CellType::Hex8) == 16 &&
                joined.countCells(mesh::CellType::Quad4) == 40 && mappedPair.audit.valid,
                "full-face mapped boxes share their interface connectivity");
        mapped.hex->quadratic = true;
        const auto higherOrder = geo::meshNativeCad(*full.model, mapped, joined);
        require(higherOrder.published && higherOrder.hex && higherOrder.hex->elevation &&
                higherOrder.hex->elevation->certifiedCells == 16 &&
                joined.nodeCount() == 225 && joined.countCells(mesh::CellType::Quad9) == 40,
                "mapped pair shares its quadratic interface nodes");
        std::set<int> mappedBodies;
        for (Index i = 0; i < joined.cellCount(); ++i) {
            const auto& cell = joined.cell(i);
            if (cell.type == mesh::CellType::Hex27) mappedBodies.insert(cell.onEntity.tag);
            if (cell.type == mesh::CellType::Quad9)
                require(cell.onEntity.tag != higherOrder.hex->interfaceFaceTags[0] &&
                        cell.onEntity.tag != higherOrder.hex->interfaceFaceTags[1],
                        "joined interface is excluded from the exterior skin");
        }
        require(mappedBodies == std::set{1, 2}, "joined volumes retain both original material IDs");
        const auto joinedBytes = bytes(joined);
        require(snapshot(*full.model) == sourceBefore, "mapped join modified source CAD");

        // A CAD assembly can store a rigid location on the compound as well
        // as transformed coordinates in its individual STEP faces.
        auto checkPlacement = [&](gp_Dir axis, double angle) {
            gp_Trsf placement;
            placement.SetRotation(gp_Ax1(gp_Pnt(-3, 2, 7), axis), angle);
            const auto located = geo::detail::OcctModelAccess::fromShape(
                BRepBuilderAPI_Transform(geo::detail::OcctModelAccess::shape(*full.model), placement, false).Shape());
            require(located.imported(), "located two-box assembly imports");
            const auto locatedBefore = snapshot(*located.model);
            auto rotatedOptions = mapped;
            for (bool quadratic : {false, true}) {
                rotatedOptions.hex->quadratic = quadratic;
                mesh::Mesh output;
                const auto rotated = geo::meshNativeCad(*located.model, rotatedOptions, output);
                require(rotated.published, geo::nativeCadMeshReasonName(rotated.reason));
                require(rotated.audit.valid && rotated.hex && rotated.hex->interfaceQuads == 4 &&
                        rotated.hex->interfaceCornerNodes == 9 && std::abs(rotated.hex->interfaceArea - 1.) < 1e-11 &&
                        std::abs(rotated.quality.minimumQuality - mappedPair.quality.minimumQuality) < 1e-11 &&
                        output.nodeCount() == (quadratic ? 225 : 45) &&
                        output.countCells(quadratic ? mesh::CellType::Hex27 : mesh::CellType::Hex8) == 16 &&
                        snapshot(*located.model) == locatedBefore,
                        "a rigid occurrence placement preserves the full-face grid, quality and source");
            }
            rotatedOptions.hex->quadratic = false;
            rotatedOptions.hex->divisions = {2, 3, 4};
            rotatedOptions.hex->endToStartRatios = {1., 1.2, 1.3};
            mesh::Mesh reference, transformed;
            require(geo::meshNativeCad(*full.model, rotatedOptions, reference).published &&
                    geo::meshNativeCad(*located.model, rotatedOptions, transformed).published &&
                    transformed.nodeCount() == reference.nodeCount(), "located graded full-face mesh");
            for (Index i = 0; i < reference.nodeCount(); ++i) {
                const Vec3 p = reference.node(i);
                const auto expected = gp_Pnt(p.x, p.y, p.z).Transformed(placement);
                const Vec3 world{expected.X(), expected.Y(), expected.Z()};
                unsigned matches = 0;
                for (Index j = 0; j < transformed.nodeCount(); ++j)
                    matches += (transformed.node(j) - world).norm() < 1e-11;
                require(matches == 1, "rotation preserves the physical direction and spacing of graded axes");
            }
            rotatedOptions.geometry.targetSize = 2.;
            rotatedOptions.hex->endToStartRatios = {1., 1., 1.2};
            for (std::uint32_t layers : {0U, 1U}) {
                rotatedOptions.hex->divisions = {2, 2, layers};
                for (const auto* model : {full.model.get(), located.model.get()}) {
                    const auto refused = geo::meshNativeCad(*model, rotatedOptions, joined);
                    require(!refused.published && refused.reason == geo::NativeCadMeshReason::UnsupportedControl &&
                            refused.destinationUnchanged && bytes(joined) == joinedBytes,
                            "one layer cannot realize a W grading ratio in either placement");
                }
            }
        };
        checkPlacement(gp_Dir(2, -4, 1), 1.83);
        checkPlacement(gp_Dir(0, 0, 1), std::acos(-1.) / 2);

        auto pad = pair({1,1,1}, BRepPrimAPI_MakeBox(4,3,1).Shape());
        auto footprintOptions = options;
        footprintOptions.allowPartialFace = true;
        const auto footprint = admitOcctBoxFaceContact(*pad.model,1,2,footprintOptions);
        const auto reverseFootprint = admitOcctBoxFaceContact(*pad.model,2,1,footprintOptions);
        require(footprint.admitted && reverseFootprint.admitted && footprint.sourceImmutabilityVerified &&
                footprint.footprint.wholeFaces == std::array{false,true} &&
                reverseFootprint.footprint.wholeFaces == std::array{true,false} &&
                footprint.footprint.normalAxis == 2 && same(footprint.footprint.lower,{1,1,1}) &&
                same(footprint.footprint.upper,{2,2,1}) && footprint.nativeSkinArea == 1 &&
                footprint.footprint.faceTags[0] == reverseFootprint.footprint.faceTags[1] &&
                footprint.footprint.faceTags[1] == reverseFootprint.footprint.faceTags[0],
                "contained footprint retains exact limits and original side tags in either body order");
        require(!admitOcctBoxFaceContact(*pad.model,1,2,options).admitted,
                "full-face-only contact policy remains strict");

        geo::NativeCadMeshOptions imprinted;
        imprinted.elements = algo::PrimitiveElements::HexDominant;
        imprinted.hex.emplace();
        imprinted.geometry.targetSize = .7;
        struct PadCase { double x, y, length, contactArea; unsigned quads, nodes; };
        constexpr PadCase padCases[]{
            {-1.,-1.,2.,2.,6,12}, {-3.,-1.,2.,2.,6,12}, {1.,1.,2.,2.,6,12},
            {2.,-1.,2.,1.,4,9}, {2.,1.5,2.,.5,2,6},
            {-4.,-1.,8.,6.,18,30}, // crossed strips: neither face contains the other
        };
        for (int normal = 0; normal < 3; ++normal) {
            for (bool below : {false, true}) {
                for (bool padFirst : {false, true}) {
                    for (const auto& c : padCases) {
                        auto assembly = padPair(normal, padFirst, below, c.x, c.y, c.length);
                        const auto originalShape = snapshot(*assembly.model);
                        mesh::Mesh output;
                        const auto mesh = geo::meshNativeCad(*assembly.model, imprinted, output);
                        require(mesh.published && mesh.audit.valid && mesh.hex && mesh.hex->interfaceQuads == c.quads &&
                                mesh.hex->interfaceCornerNodes == c.nodes &&
                                std::abs(mesh.hex->interfaceArea - c.contactArea) < 1e-12 &&
                                std::abs(mesh.quality.totalVolume - (24. + c.length)) < 1e-10 &&
                                snapshot(*assembly.model) == originalShape,
                                "overlap patch incidence, area and volume in every face orientation and body order");
                        if (normal == 2 && c.contactArea == .5) {
                            const double z = below ? 0. : 1.;
                            for (const Vec3 corner : {Vec3{2.,1.5,z}, Vec3{3.,2.,z}}) {
                                unsigned matches = 0;
                                for (Index i = 0; i < output.nodeCount(); ++i) {
                                    if (!same(output.node(i), corner)) continue;
                                    ++matches;
                                    const auto cls = output.nodeClass(i);
                                    const auto* vertex = cls.dim == 0 ? assembly.model->vertex(cls.tag) : nullptr;
                                    require(vertex && same(vertex->position(), corner), "overhang retains each body's CAD corner");
                                }
                                require(matches == 1, "contact has one node at each original CAD corner");
                            }
                        }
                    }
                }
            }
        }
        for (double dz : {.01, -.01, 1e-8, -1e-8}) {
            for (const auto [x,y,area] : {std::array{1.,1.,1.}, std::array{0.,1.,1.}, std::array{3.,2.,1.},
                                          std::array{3.5,1.,.5}, std::array{3.5,2.5,.25}}) {
                const auto displaced = pair({x,y,1+dz}, BRepPrimAPI_MakeBox(4,3,1).Shape());
                const auto refused = geo::meshNativeCad(*displaced.model, imprinted, joined);
                require(!refused.published && refused.reason == geo::NativeCadMeshReason::UnresolvedBodyInterface &&
                        refused.destinationUnchanged && bytes(joined) == joinedBytes && refused.hex &&
                        refused.hex->boxInterface && refused.hex->interfaceQuads == 0,
                        "a measured gap or material overlap preserves the destination at every pad position");
                const auto& measured = *refused.hex->boxInterface;
                require(std::abs(measured.gap - std::max(0.,dz)) < 1e-14 &&
                        std::abs(measured.overlapVolume - area*std::max(0.,-dz)) < 1e-14,
                        "refused pair measures box separation or the intersecting material");
            }
        }
        auto limitedGrid = imprinted;
        limitedGrid.geometry.maximumNodes = 3;
        const auto smallBudget = geo::meshNativeCad(*pad.model, limitedGrid, joined);
        require(!smallBudget.published && smallBudget.reason == geo::NativeCadMeshReason::BudgetExceeded &&
                smallBudget.destinationUnchanged && bytes(joined) == joinedBytes,
                "imprint grid budgets are checked before publication");
        auto partial = pair({1,.5,0});
        const auto partialBefore=snapshot(*partial.model);
        const auto partialResult=admitOcctBoxFaceContact(*partial.model,1,2,options);
        require(!partialResult.admitted && partialResult.reason==OcctBoxContactReason::PartialFaceContact &&
                partialResult.sourceImmutabilityVerified && snapshot(*partial.model)==partialBefore, "partial faces refused without changing source");
        const auto offsetFootprint = admitOcctBoxFaceContact(*partial.model,1,2,footprintOptions);
        require(offsetFootprint.admitted && offsetFootprint.footprint.wholeFaces == std::array{false,false} &&
                same(offsetFootprint.footprint.lower,{1,.5,0}) && same(offsetFootprint.footprint.upper,{1,1,1}) &&
                std::abs(offsetFootprint.nativeSkinArea-.5)<1e-12, "equal-size offset faces retain their exact overlap");
        auto explicitGrid = imprinted;
        explicitGrid.hex->divisions = {2,2,2};
        const auto unsupported = geo::meshNativeCad(*partial.model, explicitGrid, joined);
        require(!unsupported.published && unsupported.reason == geo::NativeCadMeshReason::UnsupportedControl &&
                unsupported.destinationUnchanged && bytes(joined) == joinedBytes,
                "explicit partial-face divisions are refused without publishing");
        auto overlapping = pair({.5,0,0});
        const auto overlapResult=admitOcctBoxFaceContact(*overlapping.model,1,2,options);
        require(!overlapResult.admitted && overlapResult.reason==OcctBoxContactReason::MaterialOverlap && overlapResult.sourceImmutabilityVerified,
                "positive material overlap refused");
        auto edgeOnly=pair({1,1,0});
        require(admitOcctBoxFaceContact(*edgeOnly.model,1,2,options).reason==OcctBoxContactReason::PartialFaceContact,
                "edge-only contact cannot be claimed as full face");
        auto curved=pair({2,0,0},BRepPrimAPI_MakeCylinder(.5,1).Shape());
        require(admitOcctBoxFaceContact(*curved.model,1,2,options).reason==OcctBoxContactReason::UnsupportedBody,
                "curved source not misidentified as box");
        gp_Trsf rotation;rotation.SetRotation(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)),.125);
        auto rotated=pair({2,0,0},BRepBuilderAPI_Transform(BRepPrimAPI_MakeBox(1,1,1).Shape(),rotation,true).Shape());
        require(admitOcctBoxFaceContact(*rotated.model,1,2,options).reason==OcctBoxContactReason::UnsupportedBody,
                "non-axis-aligned boxes remain unsupported");

        auto fine=coarse(*full.model,1,.2);
        const auto fineBefore=bytes(fine);
        const auto fineResult=evaluateOcctBoxContactCorners(*full.model,1,options,fine);
        require(!fineResult.published && fineResult.destinationUnchanged && fineResult.reason==OcctBoxContactReason::UnsupportedResolution && bytes(fine)==fineBefore,
                "fine request is refused transactionally");
        auto wrongBody=coarse(*full.model,2);
        const auto wrongBefore=bytes(wrongBody);
        const auto wrong=evaluateOcctBoxContactCorners(*full.model,1,options,wrongBody);
        require(!wrong.published && wrong.reason==OcctBoxContactReason::InvalidMesh && wrong.destinationUnchanged && bytes(wrongBody)==wrongBefore,
                "foreign original vertex identities refused");
        auto moved=original;moved.setNode(0,moved.node(0)+Vec3{1e-3,0,0});
        const auto movedBefore=bytes(moved);
        const auto movedResult=evaluateOcctBoxContactCorners(*full.model,1,options,moved);
        require(!movedResult.published && movedResult.reason==OcctBoxContactReason::GeometryError && bytes(moved)==movedBefore,
                "out-of-tolerance endpoint cannot be repaired by lookup");
        auto inverted=original;
        mesh::Mesh bad;
        for(Index i=0;i<inverted.nodeCount();++i)bad.addNode(inverted.node(i),inverted.nodeClass(i));
        bool reversed=false;
        for(Index i=0;i<inverted.cellCount();++i){const auto& c=inverted.cell(i);const auto* in=inverted.cellNodes(i);std::array<Index,4> ids{};int count=mesh::nodesPerCell(c.type);for(int j=0;j<count;++j)ids[j]=in[j];if(!reversed&&c.type==mesh::CellType::Tet4){std::swap(ids[0],ids[1]);reversed=true;}bad.addCell(c.type,{ids.data(),static_cast<std::size_t>(count)},c.onEntity);}
        const auto badBefore=bytes(bad);
        const auto badResult=evaluateOcctBoxContactCorners(*full.model,1,options,bad);
        require(!badResult.published && badResult.reason==OcctBoxContactReason::InvalidMesh && bytes(bad)==badBefore, "exact inverted Tet refused");
        for(std::uint64_t bound:{0ULL,1ULL,10ULL}){
            auto limited=options;limited.maximumWork=bound;
            require(admitOcctBoxFaceContact(*full.model,1,2,limited).reason==OcctBoxContactReason::BudgetExceeded,"native pair work budget charged");
            auto candidate=original;const auto before=bytes(candidate);
            require(evaluateOcctBoxContactCorners(*full.model,1,limited,candidate).reason==OcctBoxContactReason::BudgetExceeded&&bytes(candidate)==before,
                    "corner work exhaustion preserves prior mesh");
        }
        auto snapshotLimit=options;snapshotLimit.maximumSnapshotBytes=1;
        require(admitOcctBoxFaceContact(*full.model,1,2,snapshotLimit).reason==OcctBoxContactReason::BudgetExceeded,"native snapshot limit classified");
        auto workingLimit=options;workingLimit.maximumWorkingBytes=1;
        require(admitOcctBoxFaceContact(*full.model,1,2,workingLimit).reason==OcctBoxContactReason::BudgetExceeded,"logical working limit classified");
        std::atomic<bool> cancelled{true};auto stopped=options;stopped.cancellation=&cancelled;
        require(admitOcctBoxFaceContact(*full.model,1,2,stopped).reason==OcctBoxContactReason::Cancelled,"pair cancellation distinct");
        auto candidate=original;const auto candidateBefore=bytes(candidate);
        require(evaluateOcctBoxContactCorners(*full.model,1,stopped,candidate).reason==OcctBoxContactReason::Cancelled&&bytes(candidate)==candidateBefore,"corner cancellation preserves prior mesh");
        require(snapshot(*full.model)==sourceBefore,"all failures preserve source snapshot");
        std::cout<<"Native box full-face admission and transactional endpoint tests passed\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';return 1;
    }
}
