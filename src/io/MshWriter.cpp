// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/topo/ElementTraits.hpp"
#include "paacs/algo/Meshers.hpp"
#include "AtomicMeshOutput.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

namespace paacs::io {

using mesh::CellType;
using mesh::Mesh;

namespace {
const topo::ElementTraits& mshTraits(mesh::CellType t) {
    topo::ElementType et;
    if (!topo::elementTypeOf(t, et))
        throw std::invalid_argument("unknown element type in MSH export");
    return topo::traits(et);
}

using Entity = std::pair<int, int>;
constexpr std::array<std::string_view, 4> physicalPrefix{
    "CAD_VERTEX_", "CAD_EDGE_", "CAD_FACE_", "CAD_BODY_"};

struct EntityData {
    Vec3 lower{}, upper{};
    bool hasPoint = false;
    bool physical = false;

    void include(Vec3 p, int dimension) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::invalid_argument("non-finite point in MSH export");
        if (!hasPoint) {
            lower = upper = p;
            hasPoint = true;
        } else if (dimension != 0) {
            lower = {std::min(lower.x, p.x), std::min(lower.y, p.y), std::min(lower.z, p.z)};
            upper = {std::max(upper.x, p.x), std::max(upper.y, p.y), std::max(upper.z, p.z)};
        }
    }
};
} // namespace

// MSH 4.1 ASCII. Nodes and elements are grouped into entity blocks by
// classification. Positive CAD tags also identify named physical groups.
static void serializeMsh(const Mesh& m, std::ostream& os) {
    os.imbue(std::locale::classic());
    os << std::setprecision(std::numeric_limits<double>::max_digits10);

    // Reserve actual CAD IDs first so an incomplete classification never
    // acquires a physical group by colliding with a real entity.
    std::map<Entity, EntityData> entities;
    auto registerCad = [&](mesh::Classification c, int requiredDimension) {
        if (c.dim < -1 || c.dim > 3 || c.tag < -1 ||
            (requiredDimension >= 0 && c.dim >= 0 && c.dim != requiredDimension))
            throw std::invalid_argument("invalid classification in MSH export");
        if (c.dim >= 0 && c.tag > 0) entities[{c.dim, c.tag}].physical = true;
    };
    for (Index i = 0; i < m.nodeCount(); ++i) registerCad(m.nodeClass(i), -1);
    for (Index i = 0; i < m.cellCount(); ++i) {
        const auto& cell = m.cell(i);
        registerCad(cell.onEntity, mshTraits(cell.type).dimension);
    }
    const auto physicalCount = entities.size();
    std::array<int, 4> fallbackTags{};
    auto entityFor = [&](mesh::Classification c, int fallbackDimension) -> Entity {
        if (c.dim >= 0 && c.tag > 0) return {c.dim, c.tag};
        const auto dimension = c.dim >= 0 ? c.dim : fallbackDimension;
        auto& tag = fallbackTags[static_cast<std::size_t>(dimension)];
        if (tag == 0) {
            tag = 1;
            while (entities.contains({dimension, tag})) {
                if (tag == (std::numeric_limits<int>::max)())
                    throw std::length_error("no free MSH entity tag");
                ++tag;
            }
            entities.try_emplace({dimension, tag});
        }
        return {dimension, tag};
    };

    std::map<Entity, std::vector<Index>> nodeBlocks;
    for (Index i = 0; i < m.nodeCount(); ++i) {
        const auto entity = entityFor(m.nodeClass(i), 3);
        nodeBlocks[entity].push_back(i);
        entities.at(entity).include(m.node(i), entity.first);
    }
    std::map<std::tuple<int, int, int>, std::vector<Index>> elemBlocks;
    for (Index i = 0; i < m.cellCount(); ++i) {
        const auto& c = m.cell(i);
        const auto& traits = mshTraits(c.type);
        const auto entity = entityFor(c.onEntity, traits.dimension);
        elemBlocks[{entity.first, entity.second, traits.mshId}].push_back(i);
        auto& data = entities.at(entity);
        const auto* nodes = m.cellNodes(i);
        for (int j = 0; j < traits.nodeCount; ++j)
            data.include(m.node(nodes[j]), entity.first);
    }

    os << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n";
    os << "$PhysicalNames\n" << physicalCount << '\n';
    std::array<std::size_t, 4> perDimension{};
    for (const auto& [entity, data] : entities) {
        const auto [dimension, tag] = entity;
        ++perDimension[static_cast<std::size_t>(dimension)];
        if (data.physical)
            os << dimension << ' ' << tag << " \"" <<
                physicalPrefix[static_cast<std::size_t>(dimension)] << tag << "\"\n";
    }
    os << "$EndPhysicalNames\n$Entities\n" << perDimension[0] << ' ' << perDimension[1] << ' '
       << perDimension[2] << ' ' << perDimension[3] << '\n';
    for (const auto& [entity, data] : entities) {
        const auto [dimension, tag] = entity;
        // A point entity has one position. Higher-dimensional bounds cover
        // the exported mesh samples, including the element connectivity.
        os << tag << ' ' << data.lower.x << ' ' << data.lower.y << ' ' << data.lower.z;
        if (dimension != 0)
            os << ' ' << data.upper.x << ' ' << data.upper.y << ' ' << data.upper.z;
        if (data.physical)
            os << " 1 " << tag;
        else
            os << " 0";
        // Mesh classifications do not encode CAD incidence or its signs.
        if (dimension != 0) os << " 0";
        os << '\n';
    }
    os << "$EndEntities\n";

    // $Nodes: block-structured, 1-based global tags.
    os << "$Nodes\n" << nodeBlocks.size() << ' ' << m.nodeCount() << ' '
       << (m.nodeCount() ? 1 : 0) << ' '
       << m.nodeCount() << '\n';
    for (const auto& [key, ids] : nodeBlocks) {
        os << key.first << ' ' << key.second << " 0 " << ids.size() << '\n';
        for (Index i : ids) os << (i + 1) << '\n';
        for (Index i : ids) {
            const auto& p = m.node(i);
            os << p.x << ' ' << p.y << ' ' << p.z << '\n';
        }
    }
    os << "$EndNodes\n";

    // $Elements.
    os << "$Elements\n" << elemBlocks.size() << ' ' << m.cellCount() << ' '
       << (m.cellCount() ? 1 : 0) << ' ' << m.cellCount() << '\n';
    Index etag = 1;
    for (const auto& [key, ids] : elemBlocks) {
        os << std::get<0>(key) << ' ' << std::get<1>(key) << ' '
           << std::get<2>(key) << ' ' << ids.size() << '\n';
        for (Index ci : ids) {
            os << etag++;
            const auto& c = m.cell(ci);
            const Index* v = m.cellNodes(ci);
            if (c.type == CellType::Hex27) {
                // MSH numbers edges/faces in a different order from VTK.
                constexpr std::array<int, 27> vtkToMsh{
                    0, 1, 2, 3, 4, 5, 6, 7, 8, 11, 16, 9, 17, 10, 18, 19,
                    12, 15, 13, 14, 24, 22, 20, 21, 23, 25, 26};
                for (int k : vtkToMsh)
                    os << ' ' << (v[k] + 1);
            } else if (c.type == CellType::Tet10) {
                constexpr std::array<int, 10> vtkToMsh{0, 1, 2, 3, 4, 5, 6, 7, 9, 8};
                for (int k : vtkToMsh)
                    os << ' ' << (v[k] + 1);
            } else {
                for (int k = 0; k < mesh::nodesPerCell(c.type); ++k)
                    os << ' ' << (v[k] + 1);
            }
            os << '\n';
        }
    }
    os << "$EndElements\n";
}

void writeMshFile(const Mesh& m, const std::filesystem::path& path) {
    detail::writeAtomicMeshFile(path, "MSH", [&](std::ostream& stream) {
        serializeMsh(m, stream);
    });
}

void writeMsh(const Mesh& m, const std::string& path) {
    writeMshFile(m, std::filesystem::path(path));
}

} // namespace paacs::io
