// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/algo/Hex27Mesher.hpp"
#include "paacs/algo/MappedHexMesher.hpp"
#include "paacs/algo/Meshers.hpp"
#include "paacs/mesh/MeshAudit.hpp"
#include "paacs/sdk/MeshArchive.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <stdexcept>

using namespace paacs;
using mesh::CellType;

namespace {
void expect(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}

void checkTypesAndConnectivity(const mesh::Mesh& result) {
    expect(result.nodeCount() == 45 && result.countCells(CellType::Hex27) == 2 &&
               result.countCells(CellType::Quad9) == 10, "unexpected Hex27 layout");
    std::array<const Index *, 2> volumes{};
    std::size_t volume = 0;
    for (Index i = 0; i < result.cellCount(); ++i) {
        const auto& cell = result.cell(i);
        if (cell.type == CellType::Hex27) volumes.at(volume++) = result.cellNodes(i);
    }
    const auto* a = volumes[0];
    const auto* b = volumes[1];
    expect(a[21] == b[20], "interior Quad9 center is not shared");
    std::size_t shared = 0;
    for (std::size_t i = 0; i < 27; ++i)
        shared += std::find(b, b + 27, a[i]) != b + 27;
    expect(shared == 9, "interior Quad9 does not share all nine nodes");
    std::array<Vec3, 27> points{};
    for (std::size_t i = 0; i < points.size(); ++i) points[i] = result.node(a[i]);
    expect(algo::positiveHex27Jacobian(points), "positive certificate refused");
    points[26].x += 4;
    expect(!algo::positiveHex27Jacobian(points), "folded element was certified");
}

void checkFormats(const mesh::Mesh& result) {
    std::vector<std::uint8_t> bytes;
    mesh::Mesh reopened;
    expect(sdk::serializeMeshArchive(result, bytes).completed &&
               sdk::deserializeMeshArchive(bytes, reopened).completed &&
               mesh::meshHash(result) == mesh::meshHash(reopened), "archive round trip");
    const auto base = std::filesystem::temp_directory_path() /
        ("paacs-hex27-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    const auto msh = std::filesystem::path(base).replace_extension(".msh");
    const auto vtk = std::filesystem::path(base).replace_extension(".vtk");
    const struct Cleanup {
        std::filesystem::path a, b;
        ~Cleanup() {
            std::error_code error;
            std::filesystem::remove(a, error);
            std::filesystem::remove(b, error);
        }
    } cleanup{msh, vtk};
    io::writeMsh(result, msh.string());
    io::writeVtkFile(result, vtk, true);
    std::ifstream mshInput(msh), vtkInput(vtk);
    const std::string mshText((std::istreambuf_iterator<char>(mshInput)), {});
    const std::string vtkText((std::istreambuf_iterator<char>(vtkInput)), {});
    expect(vtkText.find("CELL_TYPES 2\n29\n29\n") != std::string::npos, "VTK type and body filter");
    expect(mshText.find("\n2 1 10 ") != std::string::npos, "MSH Quad9 type");
    const auto block = mshText.find("\n3 1 12 2\n");
    expect(block != std::string::npos, "MSH Hex27 type");
    const auto start = mshText.find('\n', block + 1) + 1;
    std::istringstream firstHex(mshText.substr(start, mshText.find('\n', start) - start));
    std::array<Index, 27> indices{};
    Index identifier;
    firstHex >> identifier;
    for (auto& i : indices) firstHex >> i;
    expect(static_cast<bool>(firstHex), "MSH Hex27 connectivity width");
    // Check each listed node by its independent Gmsh reference position.
    const std::array<Vec3, 27> gmsh{{
        {0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1},
        {.5,0,0},{0,.5,0},{0,0,.5},{1,.5,0},{1,0,.5},{.5,1,0},
        {1,1,.5},{0,1,.5},{.5,0,1},{0,.5,1},{1,.5,1},{.5,1,1},
        {.5,.5,0},{.5,0,.5},{0,.5,.5},{1,.5,.5},{.5,1,.5},{.5,.5,1},{.5,.5,.5}}};
    for (std::size_t i = 0; i < gmsh.size(); ++i) {
        const auto p = result.node(indices[i] - 1);
        expect(p.x == gmsh[i].x * .5 && p.y == gmsh[i].y && p.z == gmsh[i].z,
               "MSH Hex27 node order");
    }
}

void checkAnnularMap() {
    constexpr std::uint32_t sectors = 64;
    constexpr double angle = 2 * std::numbers::pi / sectors;
    mesh::Mesh source;
    expect(algo::generateMappedHexBlock({}, source).published(), "annular sector fixture");
    // Cross the angular branch cut to exercise seam-independent averaging.
    for (Index i = 0; i < source.nodeCount(); ++i) {
        const auto p = source.node(i);
        const double r = 1 + p.x;
        const double theta = std::numbers::pi + (p.y - .5) * angle;
        source.setNode(i, {r * std::cos(theta), r * std::sin(theta), p.z});
    }
    algo::Hex27Limits limits;
    limits.annulus = algo::Hex27AnnularMap{{}, {0, 0, 1}, 1, 2, 1, sectors, .001};
    mesh::Mesh curved;
    const auto result = algo::elevateHex27(source, limits, curved);
    expect(result.published && result.certifiedCells == 1 && result.maximumCadErrorEstimate < .001,
           "annular sector elevation");
    expect(std::abs(result.volume / (1.5 * angle) - 1) < 1e-6, "curved annular integral");
    const auto hash = mesh::meshHash(curved);
    limits.annulus->maximumCadError = 1e-10;
    expect(!algo::elevateHex27(source, limits, curved).published && mesh::meshHash(curved) == hash,
           "unmet curvature tolerance rollback");
}
} // namespace

int main() {
    try {
        algo::MappedHexBlockRequest request;
        request.geometry.cellsU = 2;
        mesh::Mesh source, result;
        expect(algo::generateMappedHexBlock(request, source).published(), "mapped source fixture");
        const auto before = mesh::meshHash(source);
        const auto elevated = algo::elevateHex27(source, {}, result);
        expect(elevated.published && elevated.certifiedCells == 2 && elevated.boundaryQuad9 == 10,
               algo::hex27ReasonName(elevated.reason));
        expect(mesh::meshHash(source) == before, "source was modified");
        checkTypesAndConnectivity(result);
        checkFormats(result);
        checkAnnularMap();
        auto inplace = source;
        expect(algo::elevateHex27(inplace, {}, inplace).published &&
                   mesh::meshHash(inplace) == mesh::meshHash(result), "alias promotion");
        algo::Hex27Limits tiny;
        tiny.maximumCertificateBoxes = 1;
        const auto previous = mesh::meshHash(result);
        expect(algo::elevateHex27(source, tiny, result).reason == algo::Hex27Reason::BudgetExceeded &&
                   mesh::meshHash(result) == previous, "bounded promotion rollback");
        for (Index i = 0; i < source.nodeCount(); ++i) {
            const auto p = source.node(i);
            source.setNode(i, {-p.x, p.y, p.z});
        }
        expect(algo::elevateHex27(source, {}, result).reason == algo::Hex27Reason::UncertifiedJacobian &&
                   mesh::meshHash(result) == previous, "inverted promotion rollback");
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << failure.what() << '\n';
        return 1;
    }
}
