// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "geometry_checks.hpp"
#include "paacs/algo/GeometryMesher.hpp"
#include "paacs/geometry/OcctImport.hpp"
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>
#include <BRepTools.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Geom_TrimmedCurve.hxx>
#include "paacs/geometry/OcctModel.hpp"
#include <numbers>
#include <BRep_Builder.hxx>
#include <STEPControl_Writer.hxx>
#include <TopoDS_Compound.hxx>
#include <chrono>
#include <fstream>
#include <gp_Ax1.hxx>
#include <gp_Trsf.hxx>
#include <iostream>

using namespace geometry_test;
namespace {
TopoDS_Shape prism(const std::vector<std::vector<Vec2>> &loops, gp_Vec direction) {
    std::unique_ptr<BRepBuilderAPI_MakeFace> face;
    for (std::size_t i = 0; i < loops.size(); ++i) {
        BRepBuilderAPI_MakePolygon polygon;
        for (const auto p : loops[i])
            polygon.Add(gp_Pnt(p.u, p.v, 0));
        polygon.Close();
        require(polygon.IsDone(), "OCCT polygon fixture");
        if (i == 0)
            face = std::make_unique<BRepBuilderAPI_MakeFace>(polygon.Wire(), true);
        else
            face->Add(polygon.Wire());
    }
    require(face && face->IsDone(), "OCCT face fixture");
    return BRepPrimAPI_MakePrism(face->Face(), direction).Shape();
}
struct Fixture {
    std::string name;
    TopoDS_Shape shape;
    double volume;
    bool supported = true;
};
// Original millimetre-scale solids for the meshing development corpus.
void writeEngineeringSteps(const std::filesystem::path &directory) {
    const auto box = [](double x, double y, double z, double w, double d, double h) {
        return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), w, d, h).Shape();
    };
    const auto fuse = [](const TopoDS_Shape &a, const TopoDS_Shape &b) {
        BRepAlgoAPI_Fuse joined(a, b);
        require(joined.IsDone(), "junction union");
        joined.SimplifyResult();
        return joined.Shape();
    };
    const auto post = box(1, 1, 0, 1, 1, 3);
    const auto junction = fuse(fuse(post, box(0, 1, 2, 3, 1, 1)), box(1, 0, 1, 1, 3, 1));
    const auto pocket = BRepAlgoAPI_Cut(box(0, 0, 0, 4, 3, 2), box(1, 1, 1, 2, 1, 2)).Shape();
    const auto narrowing = prism({{{0, 0}, {4, 0}, {4, .4}, {0, 1}}}, {0, 0, 2});
    gp_Trsf rotation;
    rotation.SetRotation(gp_Ax1(gp_Pnt(2, -3, 5), gp_Dir(1, 2, -3)), .61);
    const std::vector<Fixture> parts{
        {"rotated_narrowing_duct", BRepBuilderAPI_Transform(narrowing, rotation, true).Shape(), 5.6},
        {"thin_l_beam", prism({{{0, 0}, {3, 0}, {3, .25}, {.25, .25}, {.25, 2}, {0, 2}}}, {0, 0, 18}), 21.375},
        {"tight_passage", box(0, 0, 0, 3, 1, .18), .54},
        {"branch_junction", junction, 7},
        {"blind_pocket", pocket, 22},
        {"rectangular_duct", box(0, 0, 0, 4, 2, 1), 8},
        {"narrowing_passage", narrowing, 5.6},
        {"l_section", prism({{{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 2}, {0, 2}}}, {0, 0, 4}), 16}};
    std::filesystem::create_directories(directory);
    for (const auto &part : parts) {
        const auto path = directory / (part.name + ".step");
        require(!std::filesystem::exists(path), "refusing to overwrite a STEP fixture");
        STEPControl_Writer writer;
        require(writer.Transfer(part.shape, STEPControl_AsIs) == IFSelect_RetDone &&
                    writer.Write(path.string().c_str()) == IFSelect_RetDone,
                "STEP fixture write");
        const auto imported = geo::importPlanarCad(path, {});
        require(imported.imported() && std::abs(imported.cadVolume - part.volume) < 1e-8,
                part.name + ": imported volume");
    }
}
void writePadAssembly(const std::filesystem::path& path, const std::vector<TopoDS_Shape>& solids,
                      double volume) {
    require(!std::filesystem::exists(path), "refusing to overwrite the contact fixture");
    TopoDS_Compound assembly;
    BRep_Builder builder;
    builder.MakeCompound(assembly);
    for (const auto& solid : solids) builder.Add(assembly, solid);
    STEPControl_Writer writer;
    require(writer.Transfer(assembly, STEPControl_AsIs) == IFSelect_RetDone &&
            writer.Write(path.string().c_str()) == IFSelect_RetDone, "pad STEP write");
    const auto imported = geo::importOcctCad(path);
    require(imported.imported() && imported.solids == solids.size() && std::abs(imported.cadVolume - volume) < 1e-8,
            "pad STEP solids and volume");
}
void writeContactPad(const std::filesystem::path& path, double x = 2., double y = 1.) {
    writePadAssembly(path, {BRepPrimAPI_MakeBox(6., 4., 1.).Shape(),
                            BRepPrimAPI_MakeBox(gp_Pnt(x, y, 1.), 2., 1., 1.).Shape()}, 26.);
}
void writeTurnedPadFixtures(const std::filesystem::path& directory) {
    std::filesystem::create_directories(directory);
    const auto plate = BRepPrimAPI_MakeBox(6., 4., 1.).Shape();
    const auto write = [&](const char* name, double x) {
        const gp_Ax2 padAxes(gp_Pnt(x, 1., 1.), gp_Dir(0., 0., 1.), gp_Dir(4., 3., 0.));
        writePadAssembly(directory / name, {plate, BRepPrimAPI_MakeBox(padAxes, 2., 1., 1.).Shape()}, 26.);
    };
    write("turned_supported_pad.step", 2.);
    write("turned_overhanging_pad.step", 4.8);
}
void writeTwoTurnedPads(const std::filesystem::path& path) {
    const gp_Ax2 supported(gp_Pnt(1., 2., 1.), gp_Dir(0., 0., 1.), gp_Dir(4., -3., 0.));
    const gp_Ax2 overhang(gp_Pnt(6.8, 1., 1.), gp_Dir(0., 0., 1.), gp_Dir(4., 3., 0.));
    writePadAssembly(path, {BRepPrimAPI_MakeBox(8., 5., 1.).Shape(),
                            BRepPrimAPI_MakeBox(supported, 2., 1.5, 1.).Shape(),
                            BRepPrimAPI_MakeBox(overhang, 2., 1., 1.).Shape()}, 45.);
}
void writeMultiPadFixtures(const std::filesystem::path& directory, bool rotated) {
    std::filesystem::create_directories(directory);
    const auto plate = BRepPrimAPI_MakeBox(8., 5., 1.).Shape();
    const auto box = [](double x, double y, double z, double width, double depth) {
        return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), width, depth, 1.).Shape();
    };
    const auto write = [&](std::string name, std::vector<TopoDS_Shape> solids, double volume) {
        if (rotated) {
            gp_Trsf rotation;
            rotation.SetRotation(gp_Ax1(gp_Pnt(2, -3, 5), gp_Dir(1, 2, -3)), .61);
            for (auto& solid : solids)
                solid = BRepBuilderAPI_Transform(solid, rotation, true).Shape();
            name = "rotated_" + name;
        }
        writePadAssembly(directory / name, solids, volume);
    };
    write("two_unequal_pads.step", {plate, box(1., 1., 1., 2., 1.5), box(4., 2., 1., 3., 2.)}, 49.);
    write("three_body_stack.step", {plate, box(1., 1., 1., 4., 3.), box(2., 1.5, 2., 2., 1.5)}, 55.);
}
// Original extruded mounting bracket: a concave quarter-circle root fillet and a through-bore.
void writeSizingBrackets(const std::filesystem::path& directory) {
    constexpr double r = .6, bore = .65, height = 1.;
    BRepBuilderAPI_MakeWire wire;
    const auto pt = [](double x, double y) { return gp_Pnt(x, y, 0); };
    const auto line = [&](gp_Pnt a, gp_Pnt b) { wire.Add(BRepBuilderAPI_MakeEdge(a,b).Edge()); };
    line(pt(0,0),pt(6,0)); line(pt(6,0),pt(6,1.6)); line(pt(6,1.6),pt(3,1.6));
    wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(pt(3,1.6),
        pt(3-r/std::sqrt(2.),2.2-r/std::sqrt(2.)),pt(2.4,2.2)).Value()).Edge());
    line(pt(2.4,2.2),pt(2.4,3)); line(pt(2.4,3),pt(0,3)); line(pt(0,3),pt(0,0));
    const auto blank=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), gp_Vec(0,0,height)).Shape();
    auto hole=BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(1.2,1.45,-1),gp_Dir(0,0,1)),bore,height+2).Shape();
    const auto bracket=BRepAlgoAPI_Cut(blank,hole).Shape();
    gp_Trsf placement;
    placement.SetRotation(gp_Ax1(gp_Pnt(2,-3,5),gp_Dir(1,2,-3)),.61);
    const auto expected=height*(6*1.6+2.4*1.4+r*r*(1-std::numbers::pi/4)-std::numbers::pi*bore*bore);
    std::filesystem::create_directories(directory);
    for (bool rotated : {false,true}) {
        const auto path=directory/(rotated?"rotated_sizing_bracket.step":"sizing_bracket.step");
        require(!std::filesystem::exists(path),"refusing to overwrite a STEP fixture");
        STEPControl_Writer writer;
        const auto shape=rotated?BRepBuilderAPI_Transform(bracket,placement,true).Shape():bracket;
        require(writer.Transfer(shape,STEPControl_AsIs)==IFSelect_RetDone &&
                writer.Write(path.string().c_str())==IFSelect_RetDone,"bracket STEP write");
        const auto imported=geo::importOcctCad(path);
        require(imported.imported() && std::abs(imported.cadVolume-expected)<1e-8,"bracket STEP volume");
    }
}
void writeElbowSteps(const std::filesystem::path& directory, const std::vector<Fixture>& cases) {
    std::filesystem::create_directories(directory);
    for (const auto& part : cases) {
        const auto file = directory / (part.name + ".step");
        require(!std::filesystem::exists(file), "refusing to overwrite a STEP fixture");
        STEPControl_Writer writer;
        require(writer.Transfer(part.shape, STEPControl_AsIs) == IFSelect_RetDone &&
                    writer.Write(file.string().c_str()) == IFSelect_RetDone, "elbow STEP export");
        const auto imported = geo::importOcctCad(file);
        require(imported.imported() && imported.model->solids().size() == 1 &&
                    std::abs(imported.cadVolume - part.volume) < 1e-8, "elbow STEP volume");
    }
}

void writeHollowReturnElbows(const std::filesystem::path& directory) {
    constexpr double pi = std::numbers::pi, major = 3., outer = 1., bore = .6;
    const gp_Ax2 standard(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0));
    const gp_Ax2 oblique(gp_Pnt(4, -3, 8), gp_Dir(48, -36, 25), gp_Dir(3, 4, 0));
    auto bend = [&](const gp_Ax2& frame, double boreMajor) {
        const auto blank = BRepPrimAPI_MakeTorus(frame, major, outer, pi).Shape();
        const auto voidShape = BRepPrimAPI_MakeTorus(frame, boreMajor, bore, pi).Shape();
        BRepAlgoAPI_Cut wall(blank, voidShape);
        require(wall.IsDone(), "hollow return bend cut");
        return wall.Shape();
    };
    auto volume = [&](double boreMajor) { return pi*pi*(major*outer*outer - boreMajor*bore*bore); };
    writeElbowSteps(directory, {
        {"hollow_return_elbow", bend(standard, major), volume(major)},
        {"oblique_hollow_return_elbow", bend(oblique, major), volume(major)},
        {"eccentric_hollow_return_elbow", bend(standard, 3.2), volume(3.2)},
    });
}

// Extruded fluid passage with a rectangular cross section and two tangent
// straight leads. Keep the original CAD seams at both ends of the bend.
void writeEngineeringElbows(const std::filesystem::path &directory) {
    constexpr double radius = 3, width = 1, height = 1.2, lead = 2;
    constexpr double inner = radius - width / 2, outer = radius + width / 2;
    auto makeElbow = [&](double angle, double skew) {
        BRepBuilderAPI_MakeWire wire;
        auto point = [](double x, double y) { return gp_Pnt(x, y, 0); };
        auto line = [&](gp_Pnt a, gp_Pnt b) { wire.Add(BRepBuilderAPI_MakeEdge(a, b).Edge()); };
        auto bendPoint = [&](double r, double theta, double extension = 0.) {
            return point(r * std::sin(theta) + extension * std::cos(theta),
                         radius - r * std::cos(theta) + extension * std::sin(theta));
        };
        auto arc = [&](double r, bool reverse) {
            auto a = bendPoint(r, 0), b = bendPoint(r, angle);
            if (reverse)
                std::swap(a, b);
            wire.Add(
                BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(a, bendPoint(r, angle / 2), b).Value())
                    .Edge());
        };
        line(point(-lead, radius - outer + skew), bendPoint(outer, 0));
        arc(outer, false);
        line(bendPoint(outer, angle), bendPoint(outer, angle, lead));
        line(bendPoint(outer, angle, lead), bendPoint(inner, angle, lead));
        line(bendPoint(inner, angle, lead), bendPoint(inner, angle));
        arc(inner, true);
        line(point(0, radius - inner), point(-lead, radius - inner + skew));
        line(point(-lead, radius - inner + skew), point(-lead, radius - outer + skew));
        require(wire.IsDone(), "elbow perimeter");
        return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(),
                                     gp_Vec(0, 0, height))
            .Shape();
    };
    gp_Trsf turn;
    turn.SetRotation(gp_Ax1(gp_Pnt(1, 2, -1), gp_Dir(1, -2, 3)), .72);
    constexpr double quarter = std::numbers::pi / 2;
    const auto reference = makeElbow(quarter, 0);
    auto volume = [&](double angle) { return width * height * (2 * lead + radius * angle); };
    const std::vector<Fixture> cases{
        {"rectangular_elbow", reference, volume(quarter)},
        {"rotated_rectangular_elbow", BRepBuilderAPI_Transform(reference, turn, true).Shape(),
         volume(quarter)},
        {"skew_lead_elbow", makeElbow(quarter, .35), volume(quarter)},
        {"eighth_turn_elbow", makeElbow(quarter / 2, 0), volume(quarter / 2)},
        {"return_elbow", makeElbow(2 * quarter, 0), volume(2 * quarter)},
    };
    writeElbowSteps(directory, cases);
}
} // namespace
int main(int argc, char **argv) {
    const bool retain = argc == 3 && std::string(argv[1]) == "--fixtures";
    const auto directory =
        retain ? std::filesystem::path(argv[2])
               : std::filesystem::temp_directory_path() /
                     ("paacs-cad-" +
                      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        if (argc == 3 && std::string(argv[1]) == "--contact-pad") { writeContactPad(argv[2]); return 0; }
        if (argc == 3 && std::string(argv[1]) == "--turned-pads") { writeTurnedPadFixtures(argv[2]); return 0; }
        if (argc == 3 && std::string(argv[1]) == "--two-turned-pads") { writeTwoTurnedPads(argv[2]); return 0; }
        if (argc == 3 && std::string(argv[1]) == "--hollow-return-elbows") {
            writeHollowReturnElbows(argv[2]); return 0;
        }
        if (argc == 3 && (std::string(argv[1]) == "--multi-pads" || std::string(argv[1]) == "--rotated-multi-pads")) {
            writeMultiPadFixtures(argv[2], std::string(argv[1]) == "--rotated-multi-pads");
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--flush-pads") {
            const std::filesystem::path directory(argv[2]);
            std::filesystem::create_directories(directory);
            writeContactPad(directory / "flush_edge_pad.step", 0., 1.);
            writeContactPad(directory / "flush_corner_pad.step", 4., 3.);
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--overhang-pads") {
            const std::filesystem::path output(argv[2]);
            std::filesystem::create_directories(output);
            writeContactPad(output / "overhang_edge_pad.step", 5., 1.);
            writeContactPad(output / "overhang_corner_pad.step", 5., 3.5);
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--sizing-brackets") { writeSizingBrackets(argv[2]); return 0; }
        if (argc == 3 && std::string(argv[1]) == "--engineering-elbows") {
            writeEngineeringElbows(argv[2]);
            return 0;
        }
        if (argc == 3 && std::string(argv[1]) == "--engineering-steps") {
            writeEngineeringSteps(argv[2]);
            return 0;
        }
        std::filesystem::create_directories(directory);
        std::vector<Fixture> fixtures;
        fixtures.push_back({"box", BRepPrimAPI_MakeBox(2., 1., 1.).Shape(), 2});
        fixtures.push_back({"triangle", prism({{{0, 0}, {2, 0}, {.3, 1}}}, {0, 0, 1}), 1});
        const std::vector<std::vector<Vec2>> l{{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}}};
        fixtures.push_back({"concave_l", prism(l, {0, 0, 1}), 3});
        fixtures.push_back({"oblique_l", prism(l, {.2, -.1, 1}), 3});
        fixtures.push_back(
            {"through_hole",
             prism({{{0, 0}, {3, 0}, {3, 3}, {0, 3}}, {{1, 1}, {1, 2}, {2, 2}, {2, 1}}}, {0, 0, 1}),
             8});
        fixtures.push_back({"two_holes",
                            prism({{{0, 0}, {4, 0}, {4, 3}, {0, 3}},
                                   {{.5, .5}, {.5, 1.5}, {1.5, 1.5}, {1.5, .5}},
                                   {{2.5, 1.5}, {2.5, 2.5}, {3.5, 2.5}, {3.5, 1.5}}},
                                  {0, 0, 1}),
                            10});
        const auto outer = BRepPrimAPI_MakeBox(3., 3., 1.).Shape();
        const auto cut = BRepPrimAPI_MakeBox(gp_Pnt(1, 1, -1), 1., 1., 3.).Shape();
        fixtures.push_back({"boolean_cut", BRepAlgoAPI_Cut(outer, cut).Shape(), 8});
        gp_Trsf rotation;
        rotation.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 2, 3)), .73);
        fixtures.push_back({"rotated_box",
                            BRepBuilderAPI_Transform(fixtures[0].shape, rotation, true).Shape(),
                            2});
        fixtures.push_back({"thin_plate", BRepPrimAPI_MakeBox(2., 1., .002).Shape(), .004});
        fixtures.push_back({"beam_i",
                            prism({{{0, 0},
                                    {3, 0},
                                    {3, .3},
                                    {1.7, .3},
                                    {1.7, 2.7},
                                    {3, 2.7},
                                    {3, 3},
                                    {0, 3},
                                    {0, 2.7},
                                    {1.3, 2.7},
                                    {1.3, .3},
                                    {0, .3}}},
                                  {0, 0, 2}),
                            5.52});
        fixtures.push_back(
            {"slotted_plate",
             prism({{{0, 0}, {6, 0}, {6, 2}, {0, 2}}, {{.5, .5}, {.5, 1.5}, {5.5, 1.5}, {5.5, .5}}},
                   {0, 0, .05}),
             .35});
        fixtures.push_back(
            {"thin_duct",
             prism({{{0, 0}, {3, 0}, {3, 2}, {0, 2}}, {{.1, .1}, {.1, 1.9}, {2.9, 1.9}, {2.9, .1}}},
                   {.3, 0, 2}),
             1.92});
        std::vector<std::vector<Vec2>> grid{{{0, 0}, {4, 0}, {4, 4}, {0, 4}}};
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i) {
                const double x = .5 + i, y = .5 + j;
                grid.push_back({{x, y}, {x, y + .5}, {x + .5, y + .5}, {x + .5, y}});
            }
        fixtures.push_back({"perforated_plate", prism(grid, {0, 0, .15}), 2.0625});
        fixtures.push_back(
            {"cylinder", BRepPrimAPI_MakeCylinder(1., 2.).Shape(), 2 * std::acos(-1.), false});
        fixtures.push_back(
            {"sphere", BRepPrimAPI_MakeSphere(1.).Shape(), 4 * std::acos(-1.) / 3, false});
        TopoDS_Compound compound;
        BRep_Builder builder;
        builder.MakeCompound(compound);
        builder.Add(compound, fixtures[0].shape);
        builder.Add(compound, BRepPrimAPI_MakeBox(gp_Pnt(4, 0, 0), 1., 1., 1.).Shape());
        fixtures.push_back({"assembly", compound, 3, false});
        int count = 0, graded = 0;
        for (const auto &fixture : fixtures)
            for (const auto format : {geo::CadFileFormat::Step, geo::CadFileFormat::Brep}) {
                const auto path =
                    directory /
                    (fixture.name + (format == geo::CadFileFormat::Step ? ".step" : ".brep"));
                if (format == geo::CadFileFormat::Step) {
                    STEPControl_Writer writer;
                    require(writer.Transfer(fixture.shape, STEPControl_AsIs) == IFSelect_RetDone,
                            "STEP fixture transfer");
                    require(writer.Write(path.string().c_str()) == IFSelect_RetDone,
                            "STEP fixture write");
                } else
                    require(BRepTools::Write(fixture.shape, path.string().c_str()),
                            "BREP fixture write");
                geo::CadImportOptions io;
                io.format = format;
                auto imported = geo::importPlanarCad(path, io);
                if (fixture.supported) {
                    require(imported.imported(),
                            fixture.name + ": " + geo::cadImportReasonName(imported.reason) +
                                " / " + geo::polyhedralReasonName(imported.polyhedralReason));
                    require(std::abs(imported.cadVolume - fixture.volume) < 1e-8 * fixture.volume,
                            "CAD analytic volume");
                    algo::GeometryMeshingOptions options;
                    options.targetSize = .3;
                    mesh::Mesh m;
                    const auto result = algo::meshGeometryModel(*imported.model, options, m);
                    require(result.published,
                            fixture.name + ": " + algo::geometryReasonName(result.reason));
                    require(result.audit.valid, "CAD mesh boundary audit");
                    require(std::abs(positiveVolume(m) - fixture.volume) < 1e-8 * fixture.volume,
                            "CAD mesh analytic volume");
                    checkClassification(*imported.model, m, 1e-7);
                    std::cout << "{\"case\":\"" << path.filename().string()
                              << "\",\"published\":true,\"nodes\":" << m.nodeCount()
                              << ",\"cells\":" << m.cellCount()
                              << ",\"volume\":" << imported.cadVolume << "}\n";
                    if (fixture.name == "thin_plate" || fixture.name == "oblique_l" ||
                        fixture.name == "perforated_plate") {
                        algo::GeometryBodyControl c;
                        c.solidTag = imported.model->solids().at(0)->tag();
                        c.sourceFaceTag = result.analysis.bodies.at(0).targetFaceTag;
                        c.layers = 12;
                        c.endToStartLayerWidthRatio = .25;
                        options.bodyControls = {c};
                        mesh::Mesh layered;
                        const auto gr = algo::meshGeometryModel(*imported.model, options, layered);
                        require(gr.published && gr.audit.valid &&
                                    gr.analysis.bodies.at(0).layers == 12,
                                "CAD graded reverse sweep");
                        require(std::abs(positiveVolume(layered) - fixture.volume) <
                                    1e-8 * fixture.volume,
                                "CAD graded volume");
                        checkClassification(*imported.model, layered, 1e-7);
                        require(algo::analyzeMixedMeshQuality(layered).valid,
                                "CAD graded validity");
                        std::cout << "{\"case\":\"" << path.filename().string()
                                  << ":graded\",\"published\":true,\"layers\":12}\n";
                        ++graded;
                    }
                } else {
                    require(!imported.imported(), "unsupported CAD was accepted");
                    require(imported.reason == (fixture.name == "assembly"
                                                    ? geo::CadImportReason::UnsupportedSolidCount
                                                    : geo::CadImportReason::UnsupportedSurface),
                            "wrong CAD refusal");
                    std::cout << "{\"case\":\"" << path.filename().string()
                              << "\",\"published\":false,\"correct_refusal\":\""
                              << geo::cadImportReasonName(imported.reason) << "\"}\n";
                }
                io.maximumFileBytes = 1;
                require(geo::importPlanarCad(path, io).reason == geo::CadImportReason::FileBudget,
                        "CAD file budget");
                ++count;
            }
        const auto bad = directory / "malformed.brep";
        std::ofstream(bad) << "not a BREP";
        geo::CadImportOptions io;
        io.format = geo::CadFileFormat::Brep;
        require(!geo::importPlanarCad(bad, io).imported(), "malformed BREP accepted");
        require(geo::importPlanarCad(directory / "missing.step").reason ==
                    geo::CadImportReason::FileUnavailable,
                "missing CAD file");
        io.format = static_cast<geo::CadFileFormat>(255);
        require(geo::importPlanarCad(bad, io).reason == geo::CadImportReason::InvalidRequest,
                "invalid CAD format");
        std::cout << "CAD corpus: " << count << " file round trips + " << graded
                  << " graded cases and file/refusal checks passed\n";
        if (!retain)
            std::filesystem::remove_all(directory);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
