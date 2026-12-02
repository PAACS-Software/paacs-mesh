// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/algo/Hex27Mesher.hpp"
#include "paacs/algo/MappedHexMesher.hpp"
#include "paacs/mesh/MeshAudit.hpp"
#include "paacs/mesh/QuadraticVolumeAudit.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <iostream>
#include <map>
#include <span>
#include <stdexcept>

using namespace paacs;

namespace {

void expect(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

mesh::Mesh twoTets() {
    mesh::Mesh value;
    const std::array<Vec3, 5> points{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, -1}}};
    for (const auto& point : points) value.addNode(point, {3, 1});
    std::map<std::pair<Index, Index>, Index> midsides;
    const auto mid = [&](Index a, Index b) {
        const auto key = std::minmax(a, b);
        if (const auto found = midsides.find(key); found != midsides.end()) return found->second;
        return midsides.emplace(key, value.addNode((value.node(a) + value.node(b)) * .5, {3, 1})).first->second;
    };
    const auto& tet = topo::traits(topo::ElementType::Tet10);
    for (const auto& corners : {std::array<Index, 4>{0, 1, 2, 3}, std::array<Index, 4>{0, 2, 1, 4}}) {
        std::array<Index, 10> nodes{};
        std::copy(corners.begin(), corners.end(), nodes.begin());
        for (unsigned e = 0; e < tet.edgeCount; ++e)
            nodes[4 + e] = mid(corners[tet.edges[e].a], corners[tet.edges[e].b]);
        value.addCell(mesh::CellType::Tet10, nodes, {3, 1});
        for (unsigned f = 0; f < tet.faceCount; ++f) {
            const auto& face = tet.faces[f];
            const auto a = corners[face.v[0]], b = corners[face.v[1]], c = corners[face.v[2]];
            if (a < 3 && b < 3 && c < 3) continue;
            value.addCell(mesh::CellType::Tri6, {a, b, c, mid(a, b), mid(b, c), mid(c, a)}, {2, 1});
        }
    }
    return value;
}

mesh::Mesh copyWithChangedRow(const mesh::Mesh& source, Index selected, unsigned slot, bool omit) {
    mesh::Mesh value;
    for (Index n = 0; n < source.nodeCount(); ++n)
        value.addNode(source.node(n), source.nodeClass(n));
    Index extra = kInvalidIndex;
    if (!omit) {
        const auto old = source.cellNodes(selected)[slot];
        extra = value.addNode(source.node(old), source.nodeClass(old));
    }
    for (Index c = 0; c < source.cellCount(); ++c) {
        if (c == selected && omit) continue;
        const auto& cell = source.cell(c);
        const auto width = static_cast<std::size_t>(mesh::nodesPerCell(cell.type));
        std::array<Index, mesh::kMaximumCellNodes> nodes{};
        std::copy_n(source.cellNodes(c), width, nodes.begin());
        if (c == selected) nodes[slot] = extra;
        value.addCell(cell.type, std::span(nodes.data(), width), cell.onEntity);
    }
    return value;
}

void checkTets() {
    const auto value = twoTets();
    mesh::QuadraticVolumeAuditLimits limits;
    limits.requireBoundaryWinding = true;
    const auto original = mesh::meshHash(value);
    const auto valid = mesh::auditQuadraticVolume(value, limits);
    expect(valid.complete && valid.valid && valid.certifiedCells == 2 &&
               valid.interiorFaces == 1 && valid.exteriorFaces == 6, "valid pair of Tet10");
    expect(mesh::meshHash(value) == original, "audit changed the mesh");

    const auto split = mesh::auditQuadraticVolume(copyWithChangedRow(value, 0, 4, false), limits);
    expect(split.complete && !split.valid && split.certifiedCells == 2 && split.nonconformingEdges == 1,
           "coincident but disconnected edge midside was accepted");
    const auto missing = mesh::auditQuadraticVolume(copyWithChangedRow(value, 1, 0, true), limits);
    expect(missing.complete && !missing.valid && missing.missingBoundary == 1,
           "missing quadratic boundary was accepted");

    auto folded = value;
    folded.setNode(folded.cellNodes(0)[7], {0, 0, 2});
    const auto invalid = mesh::auditQuadraticVolume(folded, limits);
    expect(invalid.complete && !invalid.valid && invalid.uncertifiedTet10 == 1 &&
               invalid.firstFailingCell == 0, "nonpositive Tet10 map was accepted");

    limits.maximumJacobianChecks = 1;
    const auto exhausted = mesh::auditQuadraticVolume(value, limits);
    expect(!exhausted.complete && !exhausted.valid && exhausted.budgetExceeded, "missing certificate budget");
    std::atomic<bool> cancelled{true};
    limits.cancellation = &cancelled;
    expect(mesh::auditQuadraticVolume(value, limits).cancelled, "cancellation was ignored");
}

void checkHexes() {
    algo::MappedHexBlockRequest request;
    request.geometry.cellsU = 2;
    mesh::Mesh linear, value;
    expect(algo::generateMappedHexBlock(request, linear).published(), "linear fixture failed");
    expect(algo::elevateHex27(linear, {}, value).published, "quadratic fixture failed");
    mesh::QuadraticVolumeAuditLimits limits;
    limits.requireBoundaryWinding = true;
    const auto valid = mesh::auditQuadraticVolume(value, limits);
    expect(valid.complete && valid.valid && valid.certifiedCells == 2 &&
               valid.interiorFaces == 1 && valid.exteriorFaces == 10, "valid pair of Hex27");

    Index volume = 0;
    while (value.cell(volume).type != mesh::CellType::Hex27) ++volume;
    const auto split = mesh::auditQuadraticVolume(copyWithChangedRow(value, volume, 21, false), limits);
    expect(split.complete && !split.valid && split.certifiedCells == 2 && split.nonconformingFaces == 1,
           "coincident but disconnected face centre was accepted");
    value.setNode(value.cellNodes(volume)[26], {4, 0, 0});
    const auto invalid = mesh::auditQuadraticVolume(value, limits);
    expect(invalid.complete && !invalid.valid && invalid.uncertifiedHex27 == 1,
           "nonpositive Hex27 map was accepted");
}

} // namespace

int main() {
    try {
        checkTets();
        checkHexes();
    } catch (const std::exception& error) {
        std::cerr << "quadratic_volume_audit: " << error.what() << '\n';
        return 1;
    }
}
