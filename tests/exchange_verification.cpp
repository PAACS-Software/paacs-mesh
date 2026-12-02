// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/algo/Meshers.hpp"
#include "paacs/io/ExchangeVerification.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using namespace paacs;

namespace {
using io::ExchangeFormat;
using io::ExchangeVerificationReason;
using mesh::CellType;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct TemporaryDirectory {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("paacs-exchange-verification-" +
          std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    TemporaryDirectory() {
        require(std::filesystem::create_directory(path), "could not create test directory");
    }
    ~TemporaryDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

mesh::Mesh referenceMesh() {
    mesh::Mesh mesh;
    for (int node = 0; node < mesh::kMaximumCellNodes; ++node) {
        const double x = node == 0 ? -0.0 : std::nextafter((node + 1) / 8.0, 50.0);
        mesh.addNode({x, std::nextafter(-1.2 + node / 32.0, 4.0), node * 1e-53},
                     {node % 4, 40 + node % 5});
    }
    const auto cell = [&](CellType type, int dim, int tag, int offset) {
        std::array<Index, mesh::kMaximumCellNodes> nodes{};
        const int width = mesh::nodesPerCell(type);
        for (int k = 0; k < width; ++k) nodes[k] = (offset + k) % mesh::kMaximumCellNodes;
        mesh.addCell(type, std::span(nodes).first(static_cast<std::size_t>(width)), {dim, tag});
    };
    // Interleave entity dimensions, tags and types so the formats exercise
    // different record inventories while sharing native connectivity.
    cell(CellType::Hex27, 3, 40, 0);
    cell(CellType::Tet10, 3, 41, 5);
    cell(CellType::Quad9, 2, 41, 9);
    cell(CellType::Line3, 1, 8, 7);
    cell(CellType::Prism6, 3, 40, 1);
    cell(CellType::Tri6, 2, 41, 1);
    cell(CellType::Tet4, 3, 41, 19);
    cell(CellType::Pyramid5, 3, 40, 3);
    cell(CellType::Line2, 1, 8, 11);
    cell(CellType::Hex8, 3, 40, 2);
    cell(CellType::Tri3, 2, 47, 4);
    cell(CellType::Quad4, 2, 47, 17);
    return mesh;
}

std::string contents(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    require(static_cast<bool>(input), "could not open test export");
    return {std::istreambuf_iterator<char>(input), {}};
}

void write(const std::filesystem::path& path, const std::string& text) {
    std::ofstream output(path, std::ios::binary);
    output << text;
    output.close();
    require(static_cast<bool>(output), "could not write mutated test export");
}

std::string replace(std::string content, std::string_view from, std::string_view to) {
    const auto position = content.find(from);
    require(position != std::string::npos, "test mutation target missing");
    content.replace(position, from.size(), to);
    return content;
}

std::string swapSlots(std::string content, std::string_view blockHeader,
                      std::size_t first, std::size_t second) {
    const auto header = content.find(blockHeader);
    require(header != std::string::npos, "test MSH block missing");
    const auto begin = header + blockHeader.size();
    const auto end = content.find('\n', begin);
    require(end != std::string::npos, "test MSH row missing");
    std::istringstream row(content.substr(begin, end - begin));
    std::vector<Index> ids{std::istream_iterator<Index>(row), {}};
    std::swap(ids.at(first + 1), ids.at(second + 1)); // Skip the MSH element ID.
    std::ostringstream changed;
    changed << ids.front();
    for (std::size_t i = 1; i < ids.size(); ++i) changed << ' ' << ids[i];
    content.replace(begin, end - begin, changed.str());
    return content;
}

void checkFailure(const mesh::Mesh& mesh, const std::filesystem::path& path,
                  const std::string& text, ExchangeVerificationReason reason,
                  std::string_view field, Index id = kInvalidIndex) {
    write(path, text);
    const auto result = io::verifyMeshExchange(mesh, path);
    if (result.completed || result.reason != reason || result.issueField != field ||
        result.issueRecord != id) {
        std::cerr << io::exchangeVerificationReasonName(result.reason) << ' '
                  << result.issueField << ' ' << result.issueRecord << '\n';
        throw std::runtime_error("unexpected exchange verification result");
    }
}

void checkVtk(const mesh::Mesh& mesh, const std::filesystem::path& directory) {
    const auto path = directory / "mesh.VTK";
    const auto mutated = directory / "mutated.vtk";
    io::writeVtkFile(mesh, path, false);
    const auto full = io::verifyMeshExchange(mesh, path);
    require(full.completed && full.reason == ExchangeVerificationReason::None &&
                full.nodesChecked == 27 && full.cellsChecked == 12 &&
                full.nodeClassificationsChecked == 27 && full.cellClassificationsChecked == 12 &&
                full.defaultedCellClassifications == 0,
            "full VTK did not verify");
    const auto bytes = contents(path);
    require(full.bytes == bytes.size(), "VTK byte count");

    checkFailure(mesh, mutated, replace(bytes, "POINTS 27 double\n-0", "POINTS 27 double\n0"),
                 ExchangeVerificationReason::MeshMismatch, "coordinate", 0);
    checkFailure(mesh, mutated, replace(bytes, "POINTS 27 double\n-0",
                  "POINTS 27 double\n" + std::string(97, '8')),
                 ExchangeVerificationReason::Malformed, "coordinate", 0);
    checkFailure(mesh, mutated, replace(bytes, "CELL_TYPES 12\n29", "CELL_TYPES 12\n28"),
                 ExchangeVerificationReason::MeshMismatch, "cell_type", 0);
    checkFailure(mesh, mutated, replace(bytes, "CELL_TYPES 12\n29", "CELL_TYPES 12 29"),
                 ExchangeVerificationReason::Malformed, "cell_type");
    checkFailure(mesh, mutated, replace(bytes, "LOOKUP_TABLE default\n40", "LOOKUP_TABLE default\n43"),
                 ExchangeVerificationReason::MeshMismatch, "cell_tag", 0);
    checkFailure(mesh, mutated, bytes + "unexpected\n", ExchangeVerificationReason::Malformed,
                 "end_of_file");

    io::writeVtkFile(mesh, path, true);
    io::ExchangeVerificationLimits limits;
    const auto wrongMode = io::verifyMeshExchange(mesh, path, limits);
    require(!wrongMode.completed && wrongMode.reason == ExchangeVerificationReason::MeshMismatch,
            "full verification accepted a volume-only VTK");
    limits.volumeOnly = true;
    const auto volume = io::verifyMeshExchange(mesh, path, limits);
    require(volume.completed && volume.nodesChecked == 27 && volume.cellsChecked == 6 &&
                volume.cellClassificationsChecked == 6, "volume-only VTK did not verify");
    limits.maximumBytes = volume.bytes - 1;
    require(io::verifyMeshExchange(mesh, path, limits).reason == ExchangeVerificationReason::ResourceLimit,
            "encoded file budget ignored");
}

void checkMsh(const mesh::Mesh& mesh, const std::filesystem::path& directory) {
    const auto path = directory / "mesh.MsH";
    const auto mutated = directory / "mutated.msh";
    io::writeMshFile(mesh, path);
    const auto full = io::verifyMeshExchange(mesh, path, ExchangeFormat::Msh);
    require(full.completed && full.reason == ExchangeVerificationReason::None &&
                full.nodesChecked == 27 && full.cellsChecked == 12 &&
                full.nodeClassificationsChecked == 27 && full.cellClassificationsChecked == 12 &&
                full.defaultedNodeClassifications == 0,
            "full MSH did not verify");
    require(io::verifyMeshExchange(mesh, path).completed, "case-insensitive MSH suffix");
    const auto bytes = contents(path);
    checkFailure(mesh, mutated, swapSlots(bytes, "\n3 41 11 1\n", 8, 9),
                 ExchangeVerificationReason::MeshMismatch, "connectivity", 1);
    checkFailure(mesh, mutated, swapSlots(bytes, "\n3 40 12 1\n", 21, 22),
                 ExchangeVerificationReason::MeshMismatch, "connectivity", 0);
    checkFailure(mesh, mutated, replace(bytes, "\n3 41 11 1\n", "\n3 42 11 1\n"),
                 ExchangeVerificationReason::MeshMismatch, "msh_element_entity", 1);
    checkFailure(mesh, mutated, bytes.substr(0, bytes.find("$EndElements")),
                 ExchangeVerificationReason::Truncated, "msh_elements");
    const auto invalid = io::verifyMeshExchange(mesh, directory / "mesh.stl");
    require(!invalid.completed && invalid.reason == ExchangeVerificationReason::InvalidRequest,
            "unsupported suffix was accepted");

    io::ExchangeVerificationLimits limits;
    limits.maximumTemporaryBytes = 1;
    require(io::verifyMeshExchange(mesh, path, limits).reason == ExchangeVerificationReason::ResourceLimit,
            "MSH sort/index budget ignored");
    limits.maximumCells = 1;
    require(io::verifyMeshExchange(mesh, path, limits).reason == ExchangeVerificationReason::ResourceLimit,
            "cell count budget ignored");

    mesh::Mesh unclassified;
    unclassified.addNode({0,0,0});
    unclassified.addNode({1,0,0});
    unclassified.addNode({0,1,0});
    unclassified.addNode({0,0,1});
    unclassified.addCell(CellType::Tet4, {0,1,2,3});
    io::writeMshFile(unclassified, path);
    const auto defaults = io::verifyMeshExchange(unclassified, path);
    require(defaults.completed && defaults.defaultedNodeClassifications == 4 &&
                defaults.defaultedCellClassifications == 1,
            "available MSH default classifications not reported");
}
} // namespace

int main() {
    try {
        const TemporaryDirectory directory;
        const auto mesh = referenceMesh();
        checkVtk(mesh, directory.path);
        checkMsh(mesh, directory.path);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
