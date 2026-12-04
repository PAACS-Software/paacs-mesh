// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/io/VolWriter.hpp"
#include "AtomicMeshOutput.hpp"
#include "ExchangeReader.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace paacs::io {
namespace {

using mesh::CellType;
using mesh::Mesh;
using CornerKey = std::array<int, 4>;
using Descriptor = std::tuple<int, int, int>; // boundary, inside domain, outside domain
constexpr unsigned char boundaryRecord = 255;

struct FaceUse {
    CornerKey key;
    int cell;
    unsigned char face;
};

struct BoundaryRow {
    int cell;
    Descriptor descriptor;
};

struct VolPlan {
    std::map<int, int> domains, boundaries;
    std::vector<BoundaryRow> surfaces;
    std::vector<Descriptor> descriptors;
    int volumeCount = 0;
};

constexpr int dimension(CellType type) {
    switch (type) {
    case CellType::Tri3: case CellType::Tri6: case CellType::Quad4:
        return 2;
    case CellType::Tet4: case CellType::Tet10: case CellType::Prism6: case CellType::Hex8:
    case CellType::Pyramid5:
        return 3;
    default:
        return 0;
    }
}

const topo::ElementTraits& cellTraits(CellType type) {
    topo::ElementType element;
    if (!topo::elementTypeOf(type, element))
        throw std::invalid_argument("VOL encountered an unknown element type");
    return topo::traits(element);
}

struct Facet {
    CornerKey corners{};
    CornerKey midsides{};
    unsigned count = 0;
};

Facet facet(const Mesh& mesh, const FaceUse& use) {
    const auto type = mesh.cell(use.cell).type;
    const auto& traits = cellTraits(type);
    const auto* nodes = mesh.cellNodes(use.cell);
    Facet out;
    out.midsides.fill(-1);
    if (use.face == boundaryRecord) {
        out.count = traits.cornerCount;
        for (unsigned i = 0; i < out.count; ++i) {
            out.corners[i] = static_cast<int>(nodes[i]);
            if (type == CellType::Tri6)
                out.midsides[i] = static_cast<int>(nodes[out.count + i]);
        }
        return out;
    }

    const auto& face = traits.faces[use.face];
    out.count = face.n;
    for (unsigned i = 0; i < out.count; ++i) {
        const auto a = face.v[i];
        out.corners[i] = static_cast<int>(nodes[a]);
        if (type == CellType::Tet10) {
            const auto b = face.v[(i + 1) % out.count];
            for (unsigned e = 0; e < traits.edgeCount; ++e) {
                const auto [first, second] = traits.edges[e];
                if ((a == first && b == second) || (b == first && a == second)) {
                    out.midsides[i] = static_cast<int>(nodes[traits.cornerCount + e]);
                    break;
                }
            }
        }
    }
    return out;
}

// A matching cycle must retain both corner winding and the midside bound to
// each edge. Matching only the unordered IDs would admit crossed quads or
// a Tet10 interface whose second-order nodes disagree.
int faceSense(const Facet& a, const Facet& b) {
    if (a.count != b.count)
        return 0;
    for (unsigned shift = 0; shift < a.count; ++shift) {
        if (a.corners[0] != b.corners[shift])
            continue;
        bool forward = true, backward = true;
        for (unsigned i = 0; i < a.count; ++i) {
            const auto next = (shift + i) % a.count;
            const auto previous = (shift + a.count - i) % a.count;
            forward &= a.corners[i] == b.corners[next] && a.midsides[i] == b.midsides[next];
            backward &= a.corners[i] == b.corners[previous] &&
                        a.midsides[i] == b.midsides[(previous + a.count - 1) % a.count];
        }
        return forward ? 1 : backward ? -1 : 0;
    }
    return 0;
}

FaceUse makeFaceUse(const Mesh& mesh, Index cell, unsigned char face) {
    FaceUse use{{-1, -1, -1, -1}, static_cast<int>(cell), face};
    const auto& traits = cellTraits(mesh.cell(cell).type);
    const auto* nodes = mesh.cellNodes(cell);
    if (face == boundaryRecord) {
        for (unsigned j = 0; j < traits.cornerCount; ++j)
            use.key[j] = static_cast<int>(nodes[j]);
    } else {
        for (unsigned j = 0; j < traits.faces[face].n; ++j)
            use.key[j] = static_cast<int>(nodes[traits.faces[face].v[j]]);
    }
    std::sort(use.key.begin(), use.key.end());
    return use;
}

void validateConnectivity(const Mesh& mesh, Index id, Index expectedOffset) {
    const auto& cell = mesh.cell(id);
    const int size = mesh::nodesPerCell(cell.type);
    if (cell.first != expectedOffset || expectedOffset > mesh.connectivityCount() ||
        size > mesh.connectivityCount() - expectedOffset)
        throw std::invalid_argument("VOL encountered invalid connectivity storage");
    const auto* nodes = mesh.cellNodes(id);
    for (int i = 0; i < size; ++i) {
        if (nodes[i] < 0 || nodes[i] >= mesh.nodeCount() ||
            std::find(nodes, nodes + i, nodes[i]) != nodes + i)
            throw std::invalid_argument("VOL encountered invalid or repeated cell nodes");
    }
}

void collectSurface(const Mesh& mesh, std::span<const FaceUse> uses, VolPlan& plan) {
    const FaceUse* surface = nullptr;
    std::array<const FaceUse*, 2> owners{};
    std::size_t ownerCount = 0;
    for (const auto& use : uses) {
        if (use.face == boundaryRecord) {
            if (surface)
                throw std::invalid_argument("VOL encountered duplicate tagged faces");
            surface = &use;
        } else {
            if (ownerCount == owners.size())
                throw std::invalid_argument("VOL encountered a nonmanifold volume face");
            owners[ownerCount++] = &use;
        }
    }
    if (ownerCount == 0)
        throw std::invalid_argument("VOL encountered a tagged face with no volume owner");

    const auto ownerFace = facet(mesh, *owners[0]);
    int inside = plan.domains.at(mesh.cell(owners[0]->cell).onEntity.tag);
    int outside = 0;
    if (ownerCount == 2) {
        if (faceSense(ownerFace, facet(mesh, *owners[1])) != -1)
            throw std::invalid_argument("VOL encountered inconsistent volume face winding or high-order nodes");
        outside = plan.domains.at(mesh.cell(owners[1]->cell).onEntity.tag);
    }

    if (!surface) {
        if (outside == 0)
            throw std::invalid_argument("VOL requires a tagged face for every exterior volume face");
        if (outside != inside)
            throw std::invalid_argument("VOL requires an explicitly tagged inter-material interface");
        return;
    }

    const auto sense = faceSense(ownerFace, facet(mesh, *surface));
    if (sense == -1 && ownerCount == 2)
        std::swap(inside, outside);
    else if (sense != 1)
        throw std::invalid_argument("VOL tagged face has inconsistent winding or high-order nodes");
    const auto boundary = plan.boundaries.at(mesh.cell(surface->cell).onEntity.tag);
    plan.surfaces.push_back({surface->cell, {boundary, inside, outside}});
}

VolPlan prepare(const Mesh& mesh) {
    constexpr auto limit = (std::numeric_limits<int>::max)();
    if (mesh.nodeCount() <= 0 || mesh.nodeCount() >= limit || mesh.cellCount() >= limit)
        throw std::invalid_argument("VOL point or cell count is outside Netgen index limits");
    for (const auto& node : mesh.nodes()) {
        if (!std::isfinite(node.x) || !std::isfinite(node.y) || !std::isfinite(node.z))
            throw std::invalid_argument("VOL coordinates must be finite");
    }

    VolPlan plan;
    std::vector<FaceUse> uses;
    std::size_t useCount = 0, surfaceCount = 0;
    Index offset = 0;
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        const auto& cell = mesh.cell(i);
        const int dim = dimension(cell.type);
        if (cell.type == CellType::Hex27 || cell.type == CellType::Quad9)
            throw std::invalid_argument("VOL does not support Hex27 or Quad9. Use MDPA, MSH or VTK.");
        if (!dim)
            throw std::invalid_argument("VOL supports Tet4, Tet10, Prism6, Pyramid5, Hex8 and Tri3, Tri6, Quad4 faces");
        if (cell.onEntity.dim != dim || cell.onEntity.tag < 0)
            throw std::invalid_argument("VOL requires an explicit body or face classification on each cell");
        validateConnectivity(mesh, i, offset);
        offset += mesh::nodesPerCell(cell.type);
        if (dim == 3) {
            plan.domains.try_emplace(cell.onEntity.tag, 0);
            ++plan.volumeCount;
        } else {
            plan.boundaries.try_emplace(cell.onEntity.tag, 0);
            ++surfaceCount;
        }
        const auto count = dim == 3 ? cellTraits(cell.type).faceCount : 1u;
        if (count > uses.max_size() - useCount)
            throw std::length_error("VOL volume face count is outside the supported range");
        useCount += count;
    }
    if (!plan.volumeCount || !surfaceCount || offset != mesh.connectivityCount())
        throw std::invalid_argument("VOL requires a classified volume mesh with tagged exterior faces");
    for (auto* tags : {&plan.domains, &plan.boundaries}) {
        int id = 0;
        for (auto& [tag, dense] : *tags) {
            (void)tag;
            dense = ++id;
        }
    }

    uses.reserve(useCount);
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        if (dimension(mesh.cell(i).type) == 2) {
            uses.push_back(makeFaceUse(mesh, i, boundaryRecord));
        } else {
            const auto faceCount = cellTraits(mesh.cell(i).type).faceCount;
            for (unsigned char face = 0; face < faceCount; ++face)
                uses.push_back(makeFaceUse(mesh, i, face));
        }
    }
    std::sort(uses.begin(), uses.end(), [](const FaceUse& a, const FaceUse& b) {
        return std::tie(a.key, a.cell, a.face) < std::tie(b.key, b.cell, b.face);
    });
    plan.surfaces.reserve(surfaceCount);
    for (std::size_t first = 0; first < uses.size();) {
        auto end = first + 1;
        while (end < uses.size() && uses[end].key == uses[first].key)
            ++end;
        collectSurface(mesh, std::span(uses).subspan(first, end - first), plan);
        first = end;
    }
    std::sort(plan.surfaces.begin(), plan.surfaces.end(), [](const BoundaryRow& a, const BoundaryRow& b) {
        return a.cell < b.cell;
    });
    plan.descriptors.reserve(plan.surfaces.size());
    for (const auto& row : plan.surfaces)
        plan.descriptors.push_back(row.descriptor);
    std::sort(plan.descriptors.begin(), plan.descriptors.end());
    plan.descriptors.erase(std::unique(plan.descriptors.begin(), plan.descriptors.end()), plan.descriptors.end());
    return plan;
}

std::size_t netgenSlot(CellType type, std::size_t slot) {
    // Netgen uses the (x, y, z, origin) reference tet corner ordering and
    // lexicographic tet edges. Its Tri6 edges follow the opposite corners.
    constexpr std::array<std::size_t, 10> tet{1, 2, 3, 0, 5, 8, 4, 9, 6, 7};
    constexpr std::array<std::size_t, 6> triangle{0, 1, 2, 4, 5, 3};
    constexpr std::array<std::size_t, 6> prism{1, 2, 0, 4, 5, 3};
    switch (type) {
    case CellType::Tet4: case CellType::Tet10: return tet[slot];
    case CellType::Tri6: return triangle[slot];
    case CellType::Prism6: return prism[slot];
    default: return slot;
    }
}

void writeNodes(std::ostream& out, const Mesh& mesh, Index id) {
    const auto type = mesh.cell(id).type;
    const auto n = static_cast<std::size_t>(mesh::nodesPerCell(type));
    out << ' ' << n;
    for (std::size_t j = 0; j < n; ++j)
        out << ' ' << mesh.cellNodes(id)[netgenSlot(type, j)] + 1;
    out << '\n';
}

void serialize(std::ostream& out, const Mesh& mesh, const VolPlan& plan) {
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "# PAACS Mesh\nmesh3d\ndimension\n3\ngeomtype\n0\n";
    out << "facedescriptors\n" << plan.descriptors.size() << '\n';
    for (const auto& [bc, inside, outside] : plan.descriptors)
        out << bc - 1 << ' ' << inside << ' ' << outside << " 0 " << bc << '\n';

    out << "surfaceelements\n" << plan.surfaces.size() << '\n';
    for (const auto& row : plan.surfaces) {
        const auto& [bc, inside, outside] = row.descriptor;
        out << bc << ' ' << bc << ' ' << inside << ' ' << outside;
        writeNodes(out, mesh, row.cell);
    }

    out << "volumeelements\n" << plan.volumeCount << '\n';
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        const auto& cell = mesh.cell(i);
        if (dimension(cell.type) == 3) {
            out << plan.domains.at(cell.onEntity.tag);
            writeNodes(out, mesh, i);
        }
    }

    out << "edgesegmentsgi2\n0\npoints\n" << mesh.nodeCount() << '\n';
    for (const auto& node : mesh.nodes())
        out << node.x << ' ' << node.y << ' ' << node.z << '\n';
    out << "pointelements\n0\nmaterials\n" << plan.domains.size() << '\n';
    for (const auto& [tag, id] : plan.domains)
        out << id << " CAD_BODY_" << tag << '\n';
    out << "bcnames\n" << plan.boundaries.size() << '\n';
    for (const auto& [tag, id] : plan.boundaries)
        out << id << " CAD_FACE_" << tag << '\n';
    out << "endmesh\n";
}

} // namespace

void writeVolFile(const Mesh& mesh, const std::filesystem::path& path) {
    const auto plan = prepare(mesh);
    detail::writeAtomicMeshFile(path, "VOL", [&](std::ostream& stream) {
        serialize(stream, mesh, plan);
    });
}

void detail::verifyVol(const Mesh &mesh, Reader &read, const ExchangeVerificationLimits &limits,
                       ExchangeVerificationOutcome &out) {
    if (static_cast<std::uint64_t>(mesh.cellCount()) * 448 > limits.maximumTemporaryBytes)
        throw Failure{Reason::ResourceLimit, "vol_index"};
    VolPlan plan;
    try {
        plan = prepare(mesh);
    } catch (const std::invalid_argument &) {
        throw Failure{Reason::InvalidReference, "vol_reference"};
    }
    const auto section = [&](const char *name, std::size_t count) {
        read.field(name);
        read.line(name);
        read.match(count);
        read.endRecord();
    };
    const auto connectivity = [&](Index id) {
        const auto type = mesh.cell(id).type;
        const auto width = mesh::nodesPerCell(type);
        read.field("cell_type", id);
        read.match(width);
        read.field("connectivity", id);
        for (int k = 0; k < width; ++k)
            read.match(mesh.cellNodes(id)[netgenSlot(type, k)] + 1);
        read.endRecord();
        ++out.cellsChecked;
        ++out.cellClassificationsChecked;
    };
    read.field("vol_header");
    read.line("# PAACS Mesh");
    read.line("mesh3d");
    section("dimension", 3);
    section("geomtype", 0);
    section("facedescriptors", plan.descriptors.size());
    for (const auto &[bc, inside, outside] : plan.descriptors) {
        read.field("face_descriptor", bc);
        for (const auto expected : {bc - 1, inside, outside, 0, bc})
            read.match(expected);
        read.endRecord();
    }
    section("surfaceelements", plan.surfaces.size());
    for (const auto &row : plan.surfaces) {
        const auto [bc, inside, outside] = row.descriptor;
        read.field("boundary_id", row.cell);
        read.match(bc);
        read.match(bc);
        read.field("interface_domains", row.cell);
        read.match(inside);
        read.match(outside);
        connectivity(row.cell);
    }
    section("volumeelements", plan.volumeCount);
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        const auto &c = mesh.cell(id);
        if (dimension(c.type) != 3)
            continue;
        read.field("domain", id);
        read.match(plan.domains.at(c.onEntity.tag));
        connectivity(id);
    }
    section("edgesegmentsgi2", 0);
    section("points", mesh.nodeCount());
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        read.field("coordinate", id);
        const auto &p = mesh.node(id);
        for (const double v : {p.x, p.y, p.z})
            read.matchCoordinate(v);
        read.endRecord();
        ++out.nodesChecked;
    }
    section("pointelements", 0);
    const auto names = [&](const char *name, const auto &groups, const char *prefix) {
        section(name, groups.size());
        for (const auto &[tag, dense] : groups) {
            read.field(name, tag);
            read.match(dense);
            read.matchText(std::string(prefix) + std::to_string(tag));
            read.endRecord();
        }
    };
    names("materials", plan.domains, "CAD_BODY_");
    names("bcnames", plan.boundaries, "CAD_FACE_");
    read.field("endmesh");
    read.line("endmesh");
}

} // namespace paacs::io
