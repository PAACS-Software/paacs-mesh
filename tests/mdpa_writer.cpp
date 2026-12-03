// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/io/MdpaWriter.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using namespace paacs;

namespace {

using mesh::CellType;
using mesh::Mesh;

void require(bool result, const char* message) {
    if (!result) throw std::runtime_error(message);
}

struct TemporaryDirectory {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("paacs-mdpa-writer-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    TemporaryDirectory() {
        require(std::filesystem::create_directory(path), "could not create MDPA test directory");
    }
    ~TemporaryDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

std::string contents(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    require(static_cast<bool>(input), "could not reopen MDPA");
    return {std::istreambuf_iterator<char>(input), {}};
}

std::string_view block(std::string_view text, std::string_view header, std::string_view kind) {
    const auto begin = text.find("Begin " + std::string(header) + "\n");
    require(begin != std::string_view::npos, "MDPA Begin block missing");
    const auto first = begin + header.size() + 7;
    const auto end = text.find("End " + std::string(kind) + "\n", first);
    require(end != std::string_view::npos, "MDPA End block missing");
    return text.substr(first, end - first);
}

void requireIds(std::string_view group, std::string_view name, const std::vector<Index>& expected) {
    std::istringstream text(std::string{block(group, name, name)});
    std::vector<Index> ids{std::istream_iterator<Index>(text), {}};
    require(ids == expected, "MDPA group IDs differ");
}

Mesh twoBodies() {
    Mesh mesh;
    mesh.addNode({std::nextafter(1., 2.), 0, 0}, {2, 13});
    mesh.addNode({2, 0, 0});
    mesh.addNode({1, 1, 0});
    mesh.addNode({1, 0, 1});
    mesh.addNode({1, 0, -1});
    mesh.addNode({4, 0, 0}, {3, 99});
    mesh.addCell(CellType::Tet4, {0, 1, 2, 3}, {3, 7});
    mesh.addCell(CellType::Tet4, {0, 2, 1, 4}, {3, 8});
    mesh.addCell(CellType::Tri3, {0, 2, 1}, {2, 13});
    mesh.addCell(CellType::Tri3, {0, 1, 3}, {2, 11});
    mesh.addCell(CellType::Line2, {0, 1}, {1, 4});
    mesh.addCell(CellType::Tri3, {1, 2, 4});
    return mesh;
}

void assemblyAndOverrides(const std::filesystem::path& path) {
    const auto mesh = twoBodies();
    io::MdpaOptions options;
    options.elementTypes[CellType::Tet4] = "SmallDisplacementElement3D4N";
    options.conditionTypes[CellType::Tri3] = "SurfaceLoadCondition3D3N";
    io::writeMdpaFile(mesh, path, options);
    const auto source = contents(path);
    io::writeMdpaFile(mesh, path, options);
    require(source == contents(path), "MDPA bytes must be deterministic");
    require(block(source, "Properties 1", "Properties").empty(), "MDPA should use one empty properties block");
    require(block(source, "Elements SmallDisplacementElement3D4N", "Elements") == "1 1 1 2 3 4\n2 1 1 3 2 5\n",
            "MDPA element IDs, properties or local order differ");
    require(block(source, "Conditions SurfaceLoadCondition3D3N", "Conditions") ==
            "3 1 1 3 2\n4 1 1 2 4\n6 1 2 3 5\n", "MDPA surface condition connectivity differs");
    require(block(source, "Conditions LineCondition3D2N", "Conditions") == "5 1 1 2\n",
            "MDPA line condition connectivity differs");

    std::istringstream nodeRows(std::string{block(source, "Nodes", "Nodes")});
    Index id = 0;
    double x = 0, y = 0, z = 0;
    nodeRows >> id >> x >> y >> z;
    require(id == 1 && x == mesh.node(0).x && y == 0 && z == 0, "MDPA coordinate precision differs");

    const auto body7 = block(source, "SubModelPart CAD_BODY_7", "SubModelPart");
    const auto body8 = block(source, "SubModelPart CAD_BODY_8", "SubModelPart");
    requireIds(body7, "SubModelPartNodes", {1, 2, 3, 4});
    requireIds(body7, "SubModelPartElements", {1});
    requireIds(body7, "SubModelPartConditions", {3, 4});
    requireIds(body8, "SubModelPartNodes", {1, 2, 3, 5});
    requireIds(body8, "SubModelPartElements", {2});
    requireIds(body8, "SubModelPartConditions", {3, 6});
    require(source.find("CAD_BODY_99") == std::string::npos, "standalone node created a body group");
    const auto face = block(source, "SubModelPart CAD_FACE_13", "SubModelPart");
    requireIds(face, "SubModelPartNodes", {1, 2, 3});
    requireIds(face, "SubModelPartConditions", {3});
    const auto edge = block(source, "SubModelPart CAD_EDGE_4", "SubModelPart");
    requireIds(edge, "SubModelPartNodes", {1, 2});
    requireIds(edge, "SubModelPartConditions", {5});

    const auto expectRefusal = [&](const Mesh& candidate, const io::MdpaOptions& bad) {
        bool refused = false;
        try {
            io::writeMdpaFile(candidate, path, bad);
        } catch (const std::invalid_argument&) {
            refused = true;
        }
        require(refused && contents(path) == source, "invalid MDPA input changed the destination");
    };
    auto bad = options;
    bad.elementTypes[CellType::Tet4] = "Element3D4N\nEnd Elements";
    expectRefusal(mesh, bad);
    bad.elementTypes[CellType::Tet4] = "CustomElement3D10N";
    expectRefusal(mesh, bad);
    bad = options;
    bad.conditionTypes[CellType::Tet4] = "CustomCondition3D4N";
    expectRefusal(mesh, bad);
    auto badMesh = mesh;
    badMesh.addCell(CellType::Tet4, {0, 1, 2, 2}, {3, 7});
    expectRefusal(badMesh, options);
    badMesh = mesh;
    badMesh.addCell(CellType::Tri3, {0, 1, 2}, {3, 7});
    expectRefusal(badMesh, options);
    badMesh = mesh;
    badMesh.setNode(0, {std::numeric_limits<double>::infinity(), 0, 0});
    expectRefusal(badMesh, options);
}

void highOrderFaces(const std::filesystem::path& path) {
    Mesh mesh;
    std::vector<Index> ids;
    for (const auto point : topo::detail::kHex27Ref)
        ids.push_back(mesh.addNode({point.x, point.y, point.z}));
    mesh.addCell(CellType::Hex27, ids, {3, 1});
    mesh.addCell(CellType::Quad9, {0, 3, 2, 1, 11, 10, 9, 8, 24}, {2, 4});
    mesh.addCell(CellType::Quad9, {0, 3, 2, 1, 11, 10, 9, 8, 25}, {2, 5});
    io::writeMdpaFile(mesh, path);
    const auto source = contents(path);
    require(block(source, "Elements Element3D27N", "Elements") ==
        "1 1 1 2 3 4 5 6 7 8 9 10 11 12 17 18 19 20 13 14 15 16 25 23 22 24 21 26 27\n",
        "Hex27 native-to-Kratos permutation differs");
    const auto body = block(source, "SubModelPart CAD_BODY_1", "SubModelPart");
    const auto face4 = block(source, "SubModelPart CAD_FACE_4", "SubModelPart");
    const auto face5 = block(source, "SubModelPart CAD_FACE_5", "SubModelPart");
    requireIds(body, "SubModelPartConditions", {2});
    requireIds(face4, "SubModelPartConditions", {2});
    requireIds(face5, "SubModelPartConditions", {3});
}

} // namespace

int main() {
    try {
        const TemporaryDirectory temporary;
        assemblyAndOverrides(temporary.path / "assembly.mdpa");
        highOrderFaces(temporary.path / "hex27.mdpa");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
