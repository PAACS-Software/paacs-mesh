// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/io/MdpaWriter.hpp"
#include "paacs/topo/ElementTraits.hpp"
#include "AtomicMeshOutput.hpp"
#include "ExchangeReader.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace paacs::io {
namespace {

using mesh::CellType;
using mesh::Mesh;

constexpr std::array defaultTypes{
    std::pair{CellType::Line2,  std::string_view{"LineCondition3D2N"}},
    std::pair{CellType::Line3,  std::string_view{"LineCondition3D3N"}},
    std::pair{CellType::Tri3,   std::string_view{"SurfaceCondition3D3N"}},
    std::pair{CellType::Tri6,   std::string_view{"SurfaceCondition3D6N"}},
    std::pair{CellType::Quad4,  std::string_view{"SurfaceCondition3D4N"}},
    std::pair{CellType::Quad9,  std::string_view{"SurfaceCondition3D9N"}},
    std::pair{CellType::Tet4,   std::string_view{"Element3D4N"}},
    std::pair{CellType::Tet10,  std::string_view{"Element3D10N"}},
    std::pair{CellType::Prism6, std::string_view{"Element3D6N"}},
    std::pair{CellType::Hex8,   std::string_view{"Element3D8N"}},
    std::pair{CellType::Pyramid5, std::string_view{"Element3D5N"}},
    std::pair{CellType::Hex27,  std::string_view{"Element3D27N"}},
};

// Kratos puts vertical edges before top edges and uses a different face
// center sequence. Entries are PAACS/VTK slots in Kratos extraction order.
constexpr std::array<int, 27> kratosHex27{
     0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 16, 17,
    18, 19, 12, 13, 14, 15, 24, 22, 21, 23, 20, 25, 26
};

struct Block {
    const topo::ElementTraits& traits;
    std::string_view name;
    std::vector<Index> cells;
};

struct Group {
    std::vector<Index> elements;
    std::vector<Index> conditions;
};

using FaceKey = std::array<Index, 9>;

bool isDigit(char c) {
    return c >= '0' && c <= '9';
}

bool isLetter(char c) {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

bool validName(std::string_view name, const topo::ElementTraits& traits) {
    if (name.empty() || !isLetter(name.front()) ||
        !std::ranges::all_of(name, [](char c) { return isLetter(c) || isDigit(c); }))
        return false;
    // When the name states a node count, it must match the connectivity.
    if (!name.ends_with('N')) return true;
    const auto last = name.size() - 1;
    auto first = last;
    while (first && isDigit(name[first - 1])) --first;
    if (first == last || first == 0 || name[first - 1] != 'D') return true;
    unsigned width = 0;
    const auto parsed = std::from_chars(name.data() + first, name.data() + last, width);
    const bool otherSpace = first >= 2 && isDigit(name[first - 2]) && name[first - 2] != '3';
    return parsed.ec == std::errc{} && width == traits.nodeCount &&
           (traits.dimension != 3 || !otherSpace);
}

std::map<CellType, Block> prepareBlocks(const MdpaOptions& options) {
    std::map<CellType, Block> blocks;
    for (const auto& [cell, name] : defaultTypes) {
        topo::ElementType type{};
        if (!topo::elementTypeOf(cell, type))
            throw std::logic_error("MDPA default type has no mesh traits");
        blocks.emplace(cell, Block{topo::traits(type), name, {}});
    }
    const auto applyNames = [&](const auto& names, bool elements) {
        for (const auto& [cell, name] : names) {
            const auto block = blocks.find(cell);
            if (block == blocks.end() || (block->second.traits.dimension == 3) != elements)
                throw std::invalid_argument("MDPA type override has the wrong cell dimension");
            if (!validName(name, block->second.traits))
                throw std::invalid_argument("invalid MDPA registered type name: " + name);
            for (const auto& [defaultCell, defaultName] : defaultTypes)
                if (defaultName == name && defaultCell != cell)
                    throw std::invalid_argument("MDPA registered type name belongs to a different cell type: " + name);
            block->second.name = name;
        }
    };
    applyNames(options.elementTypes, true);
    applyNames(options.conditionTypes, false);
    std::set<std::pair<bool, std::string_view>> names;
    for (const auto& [cell, block] : blocks) {
        (void)cell;
        if (!names.emplace(block.traits.dimension == 3, block.name).second)
            throw std::invalid_argument("MDPA type name is shared by different cell types: " + std::string(block.name));
    }
    return blocks;
}

bool validClassification(mesh::Classification cls) {
    return cls == mesh::Classification{} || (cls.dim >= 0 && cls.dim <= 3 && cls.tag >= 0);
}

FaceKey surfaceKey(const Index* nodes, unsigned width) {
    FaceKey key;
    if (width > key.size()) throw std::logic_error("MDPA surface has too many nodes for a face key");
    key.fill(kInvalidIndex);
    std::copy_n(nodes, width, key.begin());
    std::ranges::sort(key);
    return key;
}

FaceKey volumeFaceKey(const Index* nodes, const topo::ElementTraits& traits, unsigned faceIndex) {
    const auto& face = traits.faces[faceIndex];
    FaceKey key;
    key.fill(kInvalidIndex);
    std::size_t width = 0;
    const auto append = [&](Index node) {
        if (width == key.size()) throw std::logic_error("MDPA volume face exceeds the supported node count");
        key[width++] = node;
    };
    const auto corners = std::span{face.v}.first(face.n);
    for (const auto corner : corners) append(nodes[corner]);
    if (traits.nodeCount != traits.cornerCount) {
        for (unsigned k = 0; k < traits.edgeCount; ++k) {
            const auto [a, b] = traits.edges[k];
            if (std::ranges::find(corners, a) != corners.end() && std::ranges::find(corners, b) != corners.end())
                append(nodes[traits.cornerCount + k]);
        }
        if (traits.type == topo::ElementType::Hex27) {
            const auto& centerOrder = topo::detail::kHex27CenterFaces;
            const auto slot = std::ranges::find(centerOrder, faceIndex) - centerOrder.begin();
            append(nodes[20 + slot]);
        }
    }
    std::ranges::sort(key);
    return key;
}

void uniqueIds(std::vector<Index>& ids) {
    std::ranges::sort(ids);
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
}

void assignBodyConditions(const Mesh& mesh, const std::map<CellType, Block>& blocks,
                          std::map<int, Group>& bodies, std::uint64_t remainingMatches) {
    if (bodies.empty()) return;
    std::map<FaceKey, std::vector<Index>> surfaces;
    for (const auto& [cell, block] : blocks) {
        (void)cell;
        if (block.traits.dimension == 2)
            for (const auto id : block.cells)
                surfaces[surfaceKey(mesh.cellNodes(id), block.traits.nodeCount)].push_back(id);
    }
    if (surfaces.empty()) return;
    for (auto& [tag, body] : bodies) {
        (void)tag;
        for (const auto id : body.elements) {
            const auto& traits = blocks.at(mesh.cell(id).type).traits;
            const auto* nodes = mesh.cellNodes(id);
            for (unsigned faceIndex = 0; faceIndex < traits.faceCount; ++faceIndex) {
                const auto found = surfaces.find(volumeFaceKey(nodes, traits, faceIndex));
                if (found != surfaces.end()) {
                    if (found->second.size() > remainingMatches)
                        throw std::length_error("MDPA body condition index exceeds its budget");
                    remainingMatches -= found->second.size();
                    body.conditions.insert(body.conditions.end(), found->second.begin(), found->second.end());
                }
            }
        }
        uniqueIds(body.conditions);
    }
}

void collectMesh(const Mesh& mesh, std::map<CellType, Block>& blocks,
                 std::map<int, Group>& bodies, std::map<int, Group>& faces,
                 std::map<int, Group>& edges, std::uint64_t maximumMatches = UINT64_MAX) {
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        const auto& p = mesh.node(id);
        const auto cls = mesh.nodeClass(id);
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z) || !validClassification(cls))
            throw std::invalid_argument("invalid MDPA node at index " + std::to_string(id));
    }

    Index offset = 0;
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        const auto& cell = mesh.cell(id);
        const auto found = blocks.find(cell.type);
        if (found == blocks.end())
            throw std::invalid_argument("unsupported MDPA cell type at index " + std::to_string(id));
        auto& block = found->second;
        const auto width = block.traits.nodeCount;
        const auto cls = cell.onEntity;
        if (cell.first != offset || width > mesh.connectivityCount() - offset ||
            !validClassification(cls) || (cls.dim != -1 && cls.dim != block.traits.dimension))
            throw std::invalid_argument("invalid MDPA cell at index " + std::to_string(id));

        const auto* nodes = mesh.cellNodes(id);
        for (unsigned k = 0; k < width; ++k)
            if (nodes[k] < 0 || nodes[k] >= mesh.nodeCount() || std::find(nodes, nodes + k, nodes[k]) != nodes + k)
                throw std::invalid_argument("invalid MDPA connectivity for cell at index " + std::to_string(id));
        offset += width;
        block.cells.push_back(id);
        if (cls.tag > 0 && cls.dim == 3) bodies[cls.tag].elements.push_back(id);
        if (cls.tag > 0 && cls.dim == 2) faces[cls.tag].conditions.push_back(id);
        if (cls.tag > 0 && cls.dim == 1) edges[cls.tag].conditions.push_back(id);
    }
    if (offset != mesh.connectivityCount())
        throw std::invalid_argument("invalid MDPA connectivity length");
    assignBodyConditions(mesh, blocks, bodies, maximumMatches);
}

void writeBlocks(std::ostream& out, const Mesh& mesh, const std::map<CellType, Block>& blocks, bool elements) {
    const std::string_view section = elements ? "Elements" : "Conditions";
    for (const auto& [cell, block] : blocks) {
        if (block.cells.empty() || (block.traits.dimension == 3) != elements) continue;
        out << "Begin " << section << ' ' << block.name << '\n';
        for (const auto id : block.cells) {
            out << id + 1 << " 1";
            const auto* nodes = mesh.cellNodes(id);
            if (cell == CellType::Hex27) {
                for (const auto slot : kratosHex27) out << ' ' << nodes[slot] + 1;
            } else {
                for (unsigned slot = 0; slot < block.traits.nodeCount; ++slot) out << ' ' << nodes[slot] + 1;
            }
            out << '\n';
        }
        out << "End " << section << "\n\n";
    }
}

void writeGroupIds(std::ostream& out, std::string_view kind, const std::vector<Index>& ids) {
    if (ids.empty()) return;
    out << "    Begin SubModelPart" << kind << '\n';
    for (const auto id : ids) out << "        " << id + 1 << '\n';
    out << "    End SubModelPart" << kind << '\n';
}

void writeGroups(std::ostream& out, const Mesh& mesh, const std::map<int, Group>& groups,
                 std::string_view prefix, std::vector<bool>& seen, std::vector<Index>& nodes) {
    for (const auto& [tag, group] : groups) {
        const auto remember = [&](Index id) {
            const auto index = static_cast<std::size_t>(id);
            if (!seen[index]) {
                seen[index] = true;
                nodes.push_back(id);
            }
        };
        for (const auto* cells : {&group.elements, &group.conditions})
            for (const auto id : *cells) {
                const auto* connectivity = mesh.cellNodes(id);
                const auto width = mesh::nodesPerCell(mesh.cell(id).type);
                for (int slot = 0; slot < width; ++slot) remember(connectivity[slot]);
            }
        std::ranges::sort(nodes);
        out << "Begin SubModelPart " << prefix << tag << '\n';
        writeGroupIds(out, "Nodes", nodes);
        writeGroupIds(out, "Elements", group.elements);
        writeGroupIds(out, "Conditions", group.conditions);
        out << "End SubModelPart\n\n";
        for (const auto id : nodes) seen[static_cast<std::size_t>(id)] = false;
        nodes.clear();
    }
}

} // namespace

void writeMdpaFile(const Mesh& mesh, const std::filesystem::path& path, const MdpaOptions& options) {
    auto blocks = prepareBlocks(options);
    std::map<int, Group> bodies;
    std::map<int, Group> faces;
    std::map<int, Group> edges;
    collectMesh(mesh, blocks, bodies, faces, edges);
    detail::writeAtomicMeshFile(path, "MDPA", [&](std::ostream& out) {
        out.imbue(std::locale::classic());
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        out << "Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 1\nEnd Properties\n\nBegin Nodes\n";
        for (Index id = 0; id < mesh.nodeCount(); ++id) {
            const auto& p = mesh.node(id);
            out << id + 1 << ' ' << p.x << ' ' << p.y << ' ' << p.z << '\n';
        }
        out << "End Nodes\n\n";
        writeBlocks(out, mesh, blocks, true);
        writeBlocks(out, mesh, blocks, false);
        std::vector<bool> seen(static_cast<std::size_t>(mesh.nodeCount()));
        std::vector<Index> nodes;
        writeGroups(out, mesh, bodies, "CAD_BODY_", seen, nodes);
        writeGroups(out, mesh, faces, "CAD_FACE_", seen, nodes);
        writeGroups(out, mesh, edges, "CAD_EDGE_", seen, nodes);
    });
}

// Read the emitted dialect against the archive. CAD membership is reconstructed
// from native classifications and complete faces, including shared midside nodes.
void detail::verifyMdpa(const Mesh &mesh, Reader &read, const ExchangeVerificationLimits &limits,
                        ExchangeVerificationOutcome &out) {
    const auto cells = static_cast<std::uint64_t>(mesh.cellCount());
    const auto nodes = static_cast<std::uint64_t>(mesh.nodeCount());
    const auto slots = static_cast<std::uint64_t>(mesh.connectivityCount());
    if (cells * 384 + slots * 32 + nodes * 16 > limits.maximumTemporaryBytes)
        throw Failure{Reason::ResourceLimit, "mdpa_index"};
    const MdpaOptions defaults;
    std::map<CellType, Block> blocks;
    try {
        blocks = prepareBlocks(limits.mdpaTypes ? *limits.mdpaTypes : defaults);
    } catch (const std::invalid_argument &) {
        throw Failure{Reason::InvalidRequest, "mdpa_types"};
    }
    std::map<int, Group> bodies, faces, edges;
    try {
        collectMesh(mesh, blocks, bodies, faces, edges, slots);
    } catch (const std::length_error &) {
        throw Failure{Reason::ResourceLimit, "mdpa_group_index"};
    } catch (const std::invalid_argument &) {
        throw Failure{Reason::InvalidReference, "mdpa_reference"};
    }
    const auto line = [&](std::string_view text) {
        read.skipEmptyLines();
        read.line(text);
    };
    read.field("mdpa_header");
    line("Begin ModelPartData");
    line("End ModelPartData");
    line("Begin Properties 1");
    line("End Properties");
    line("Begin Nodes");
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        read.field("node_id", id);
        read.match(id + 1);
        read.field("coordinate", id);
        const auto &p = mesh.node(id);
        for (const double v : {p.x, p.y, p.z})
            read.matchCoordinate(v);
        read.endRecord();
        ++out.nodesChecked;
    }
    line("End Nodes");
    for (const bool elements : {true, false}) {
        const std::string section = elements ? "Elements" : "Conditions";
        std::set<std::string> used;
        for (const auto &[cell, block] : blocks) {
            if (block.cells.empty() || (block.traits.dimension == 3) != elements)
                continue;
            read.field("cell_type", block.cells.front());
            read.skipEmptyLines();
            read.expect("Begin");
            read.expect(section);
            const auto name = read.identifier(static_cast<std::size_t>(std::min<std::uint64_t>(
                limits.maximumTemporaryBytes / blocks.size(), limits.maximumBytes)));
            if ((limits.mdpaTypes && name != block.name) || !validName(name, block.traits) ||
                !used.insert(name).second)
                read.fail(Reason::MeshMismatch);
            for (const auto &[other, declared] : defaultTypes)
                if (declared == name && other != cell)
                    read.fail(Reason::MeshMismatch);
            read.endRecord();
            for (const auto id : block.cells) {
                read.field("cell_id", id);
                read.match(id + 1);
                read.field("property_id", id);
                read.match(1);
                read.field("connectivity", id);
                const auto *ids = mesh.cellNodes(id);
                for (unsigned k = 0; k < block.traits.nodeCount; ++k)
                    read.match(ids[cell == CellType::Hex27 ? kratosHex27[k] : k] + 1);
                read.endRecord();
                ++out.cellsChecked;
            }
            line("End " + section);
        }
    }
    const auto verifyIds = [&](std::string_view kind, const auto &ids, const char *field) {
        if (ids.empty())
            return;
        const auto section = std::string("SubModelPart") + std::string(kind);
        line("Begin " + section);
        for (const Index id : ids) {
            read.field(field, id);
            read.match(id + 1);
            read.endRecord();
        }
        line("End " + section);
    };
    std::vector<bool> seen(static_cast<std::size_t>(mesh.nodeCount()));
    const auto groups = [&](const auto &map, const char *prefix) {
        for (const auto &[tag, group] : map) {
            read.field("submodel_part", tag);
            read.skipEmptyLines();
            read.expect("Begin");
            read.expect("SubModelPart");
            read.matchText(std::string(prefix) + std::to_string(tag));
            read.endRecord();
            std::vector<Index> members;
            for (const auto *records : {&group.elements, &group.conditions})
                for (const auto id : *records) {
                    const auto *ids = mesh.cellNodes(id);
                    for (int k = 0; k < mesh::nodesPerCell(mesh.cell(id).type); ++k) {
                        if (!seen[ids[k]])
                            members.push_back(ids[k]);
                        seen[ids[k]] = true;
                    }
                }
            std::ranges::sort(members);
            for (const auto id : members)
                seen[id] = false;
            verifyIds("Nodes", members, "submodel_node");
            verifyIds("Elements", group.elements, "submodel_element");
            verifyIds("Conditions", group.conditions, "submodel_condition");
            read.field("submodel_part", tag);
            line("End SubModelPart");
        }
    };
    groups(bodies, "CAD_BODY_");
    groups(faces, "CAD_FACE_");
    groups(edges, "CAD_EDGE_");
    for (Index id = 0; id < mesh.cellCount(); ++id)
        if (mesh.cell(id).onEntity.tag > 0)
            ++out.cellClassificationsChecked;
}

} // namespace paacs::io
