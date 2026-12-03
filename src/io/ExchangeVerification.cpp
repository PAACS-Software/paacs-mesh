// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/io/ExchangeVerification.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <compare>
#include <fstream>
#include <limits>
#include <locale>
#include <new>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace paacs::io {
namespace {
using Reason = ExchangeVerificationReason;
using mesh::CellType;
using mesh::Classification;
using mesh::Mesh;

struct Failure {
    Reason reason;
    const char* field;
    Index record = kInvalidIndex;
};

class Reader {
public:
    Reader(const std::filesystem::path& path, std::uint64_t limit)
        : limit_(limit) {
        if (!input_.open(path, std::ios::in | std::ios::binary))
            throw Failure{Reason::IoError, "file"};
    }

    void field(const char* name, Index record = kInvalidIndex) noexcept {
        field_ = name;
        record_ = record;
    }

    [[noreturn]] void fail(Reason reason) const {
        throw Failure{reason, field_, record_};
    }

    void line(std::string_view expected) {
        std::size_t used = 0;
        int character = peek();
        while (character != '\n') {
            if (character == eof) fail(Reason::Truncated);
            if (used == token_.size()) fail(Reason::Malformed);
            token_[used++] = static_cast<char>(take());
            character = peek();
        }
        take();
        if (used && token_[used - 1] == '\r') --used;
        if (std::string_view(token_.data(), used) != expected) fail(Reason::Malformed);
    }

    void expect(std::string_view expected) {
        if (token() != expected) fail(Reason::Malformed);
    }

    bool oneOf(std::string_view first, std::string_view second) {
        const auto actual = token();
        if (actual == first) return true;
        if (actual == second) return false;
        fail(Reason::Malformed);
    }

    void matchText(std::string_view expected) {
        if (token() != expected) fail(Reason::MeshMismatch);
    }

    void endRecord() {
        skipHorizontalSpace();
        if (peek() == eof) fail(Reason::Truncated);
        if (peek() != '\n') fail(Reason::Malformed);
        take();
    }

    template<class T>
    T number() {
        const auto word = token();
        T value{};
        const char* const end = word.data() + word.size();
        if constexpr (requires { std::from_chars(word.data(), end, value); }) {
            const auto parsed = std::from_chars(word.data(), end, value);
            if (parsed.ec != std::errc{} || parsed.ptr != end) fail(Reason::Malformed);
        } else {
            // Older libc++ has integral from_chars only.
            if (word.front() == '+' || word.find_first_of("xX") != std::string_view::npos)
                fail(Reason::Malformed);
            std::istringstream input{std::string(word)};
            input.imbue(std::locale::classic());
            input >> std::noskipws >> value;
            // Locale-backed stream extraction may set failbit for a valid
            // subnormal. The exact comparison below still checks its value.
            if (!input.eof() || (!input && std::fpclassify(value) != FP_SUBNORMAL))
                fail(Reason::Malformed);
            const auto significand = word.substr(0, word.find_first_of("eE"));
            if (value == T{} && significand.find_first_of("123456789") != std::string_view::npos)
                fail(Reason::Malformed);
        }
        return value;
    }

    template<class T>
    void match(T expected) {
        if (number<T>() != expected) fail(Reason::MeshMismatch);
    }

    void matchCoordinate(double expected) {
        const double actual = number<double>();
        if (!std::isfinite(actual)) fail(Reason::Malformed);
        if (std::bit_cast<std::uint64_t>(actual) != std::bit_cast<std::uint64_t>(expected))
            fail(Reason::MeshMismatch);
    }

    void finish() {
        field("end_of_file");
        while (recordSpace(peek())) take();
        if (peek() != eof) fail(Reason::Malformed);
    }

    std::uint64_t consumed() const noexcept { return consumed_; }

private:
    static constexpr int eof = std::char_traits<char>::eof();

    int peek() { return input_.sgetc(); }
    int take() {
        if (consumed_ >= limit_) fail(Reason::ResourceLimit);
        const int character = input_.sbumpc();
        if (character != eof) ++consumed_;
        return character;
    }
    static bool horizontalSpace(int character) noexcept {
        return character == ' ' || character == '\r' || character == '\t';
    }
    static bool recordSpace(int character) noexcept {
        return character == '\n' || horizontalSpace(character);
    }
    void skipHorizontalSpace() {
        while (horizontalSpace(peek())) take();
    }
    std::string_view token() {
        skipHorizontalSpace();
        std::size_t used = 0;
        int character = peek();
        if (character == eof) fail(Reason::Truncated);
        if (character == '\n') fail(Reason::Malformed);
        while (character != eof && !recordSpace(character)) {
            if (used == token_.size() || character < 33 || character > 126)
                fail(Reason::Malformed);
            token_[used++] = static_cast<char>(take());
            character = peek();
        }
        return {token_.data(), used};
    }

    std::filebuf input_;
    std::array<char, 96> token_{};
    std::uint64_t limit_, consumed_ = 0;
    const char* field_ = "file";
    Index record_ = kInvalidIndex;
};

struct FormatIds {
    int vtk, msh, dimension;
};

FormatIds formatIds(CellType type) noexcept {
    // Explicit file specifications, independent of the writer lookup.
    switch (type) {
        case CellType::Line2: return {3, 1, 1};
        case CellType::Line3: return {21, 8, 1};
        case CellType::Tri3: return {5, 2, 2};
        case CellType::Tri6: return {22, 9, 2};
        case CellType::Quad4: return {9, 3, 2};
        case CellType::Tet4: return {10, 4, 3};
        case CellType::Tet10: return {24, 11, 3};
        case CellType::Prism6: return {13, 6, 3};
        case CellType::Hex8: return {12, 5, 3};
        case CellType::Pyramid5: return {14, 7, 3};
        case CellType::Quad9: return {28, 10, 2};
        case CellType::Hex27: return {29, 12, 3};
    }
    return {};
}

using topo::RefCoord;

constexpr RefCoord mshTet10[] = {
    {0,0,0},{1,0,0},{0,1,0},{0,0,1},
    {.5,0,0},{.5,.5,0},{0,.5,0},{0,0,.5},{0,.5,.5},{.5,0,.5}
};
constexpr RefCoord mshHex27[] = {
    {-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
    {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1},
    {0,-1,-1},{-1,0,-1},{-1,-1,0},{1,0,-1},{1,-1,0},{0,1,-1},
    {1,1,0},{-1,1,0},{0,-1,1},{-1,0,1},{1,0,1},{0,1,1},
    {0,0,-1},{0,-1,0},{-1,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,0}
};

template<std::size_t N>
consteval auto mshOrder(const RefCoord (&msh)[N], const RefCoord (&native)[N]) {
    std::array<std::size_t, N> order{};
    std::array<bool, N> used{};
    for (std::size_t position = 0; position < N; ++position) {
        std::size_t match = 0;
        for (; match < N; ++match)
            if (msh[position].x == native[match].x && msh[position].y == native[match].y &&
                msh[position].z == native[match].z) break;
        if (match == N || used[match]) throw "MSH reference nodes do not match the native element";
        used[match] = true;
        order[position] = match;
    }
    return order;
}

// Derive the permutation from reference locations rather than mirroring the
// writer's index arrays. VTK follows the canonical native representation.
constexpr auto mshTetOrder = mshOrder(mshTet10, topo::detail::kTet10Ref);
constexpr auto mshHexOrder = mshOrder(mshHex27, topo::detail::kHex27Ref);

std::size_t mshSlot(CellType type, std::size_t position) noexcept {
    if (type == CellType::Tet10) return mshTetOrder[position];
    if (type == CellType::Hex27) return mshHexOrder[position];
    return position;
}

bool validClassification(Classification value) noexcept {
    return value.dim >= -1 && value.dim <= 3 && value.tag >= -1;
}

void validateReference(const Mesh& mesh) {
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        const auto& p = mesh.node(id);
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z) ||
            !validClassification(mesh.nodeClass(id)))
            throw Failure{Reason::InvalidReference, "reference_node", id};
    }
    Index used = 0;
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        const auto& cell = mesh.cell(id);
        const auto width = mesh::nodesPerCell(cell.type);
        if (!formatIds(cell.type).dimension || width <= 0 ||
            !validClassification(cell.onEntity) || cell.first != used ||
            used > mesh.connectivityCount() || width > mesh.connectivityCount() - used)
            throw Failure{Reason::InvalidReference, "reference_cell", id};
        const auto* nodes = mesh.cellNodes(id);
        for (int slot = 0; slot < width; ++slot)
            if (nodes[slot] < 0 || nodes[slot] >= mesh.nodeCount())
                throw Failure{Reason::InvalidReference, "reference_connectivity", id};
        used += width;
    }
    if (used != mesh.connectivityCount())
        throw Failure{Reason::InvalidReference, "reference_connectivity"};
}

void verifyPoint(Reader& read, const Vec3& p, Index id) {
    read.field("coordinate", id);
    read.matchCoordinate(p.x);
    read.matchCoordinate(p.y);
    read.matchCoordinate(p.z);
    read.endRecord();
}

void vtkScalar(Reader& read, const char* name) {
    read.expect("SCALARS");
    read.expect(name);
    read.expect("int");
    read.match(1);
    read.endRecord();
    read.expect("LOOKUP_TABLE");
    read.expect("default");
    read.endRecord();
}

void verifyVtk(const Mesh& mesh, Reader& read, bool volumeOnly,
               ExchangeVerificationOutcome& out) {
    read.field("vtk_header");
    read.line("# vtk DataFile Version 3.0");
    read.line("PAACS Mesh output");
    read.line("ASCII");
    read.expect("DATASET");
    read.expect("UNSTRUCTURED_GRID");
    read.endRecord();
    read.field("node_count");
    read.expect("POINTS");
    read.match(mesh.nodeCount());
    read.expect("double");
    read.endRecord();
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        verifyPoint(read, mesh.node(id), id);
        ++out.nodesChecked;
    }

    const auto keep = [&](Index id) { return !volumeOnly || formatIds(mesh.cell(id).type).dimension == 3; };
    std::uint64_t cells = 0, words = 0;
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        if (!keep(id)) continue;
        ++cells;
        words += static_cast<unsigned>(1 + mesh::nodesPerCell(mesh.cell(id).type));
    }
    read.field("cell_count");
    read.expect("CELLS");
    read.match(cells);
    read.match(words);
    read.endRecord();
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        if (!keep(id)) continue;
        read.field("connectivity", id);
        const auto width = mesh::nodesPerCell(mesh.cell(id).type);
        read.match(width);
        const auto* nodes = mesh.cellNodes(id);
        for (int slot = 0; slot < width; ++slot) read.match(nodes[slot]);
        read.endRecord();
    }

    read.field("cell_type");
    read.expect("CELL_TYPES");
    read.match(cells);
    read.endRecord();
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        if (!keep(id)) continue;
        read.field("cell_type", id);
        read.match(formatIds(mesh.cell(id).type).vtk);
        read.endRecord();
        ++out.cellsChecked;
    }

    read.field("cell_classification");
    read.expect("CELL_DATA");
    read.match(cells);
    read.endRecord();
    vtkScalar(read, "entity_tag");
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        if (!keep(id)) continue;
        read.field("cell_tag", id);
        read.match(mesh.cell(id).onEntity.tag);
        read.endRecord();
    }
    read.field("cell_classification");
    vtkScalar(read, "entity_dimension");
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        if (!keep(id)) continue;
        read.field("cell_dimension", id);
        read.match(mesh.cell(id).onEntity.dim);
        read.endRecord();
        ++out.cellClassificationsChecked;
    }

    read.field("node_classification");
    read.expect("POINT_DATA");
    read.match(mesh.nodeCount());
    read.endRecord();
    vtkScalar(read, "entity_tag");
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        read.field("node_tag", id);
        read.match(mesh.nodeClass(id).tag);
        read.endRecord();
    }
    read.field("node_classification");
    vtkScalar(read, "entity_dimension");
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        read.field("node_dimension", id);
        read.match(mesh.nodeClass(id).dim);
        read.endRecord();
        ++out.nodeClassificationsChecked;
    }
}

struct Entity {
    int dimension, tag;
    auto operator<=>(const Entity&) const = default;
};
struct MshRow {
    Entity entity;
    int type;
    Index id;
    auto operator<=>(const MshRow&) const = default;
};

Entity legacyMshEntity(Classification source) noexcept {
    return {source.dim < 0 ? 3 : source.dim, source.tag < 0 ? 1 : source.tag};
}

struct MshBounds {
    Vec3 lower{}, upper{};
    bool initialized = false;

    void add(const Vec3& p, int dimension) noexcept {
        if (!initialized) {
            lower = upper = p;
            initialized = true;
        } else if (dimension != 0) {
            lower = {std::min(lower.x, p.x), std::min(lower.y, p.y), std::min(lower.z, p.z)};
            upper = {std::max(upper.x, p.x), std::max(upper.y, p.y), std::max(upper.z, p.z)};
        }
    }
};

template<class Visit>
std::uint64_t visitBlocks(std::span<const MshRow> rows, Visit visit) {
    std::uint64_t count = 0;
    for (std::size_t begin = 0; begin < rows.size();) {
        std::size_t end = begin + 1;
        while (end < rows.size() && rows[begin].entity == rows[end].entity &&
               rows[begin].type == rows[end].type) ++end;
        visit(rows.subspan(begin, end - begin));
        ++count;
        begin = end;
    }
    return count;
}

void verifyMsh(const Mesh& mesh, Reader& read, const ExchangeVerificationLimits& limits,
               ExchangeVerificationOutcome& out) {
    read.field("msh_header");
    read.line("$MeshFormat");
    read.line("4.1 0 8");
    read.line("$EndMeshFormat");
    read.field("msh_entities");
    const bool physicalNames = read.oneOf("$PhysicalNames", "$Entities");
    read.endRecord();
    const auto nodeCount = static_cast<std::uint64_t>(mesh.nodeCount());
    const auto cellCount = static_cast<std::uint64_t>(mesh.cellCount());
    const auto temporaryLimit = std::min(limits.maximumTemporaryBytes,
        static_cast<std::uint64_t>((std::numeric_limits<std::size_t>::max)()));
    constexpr auto rowBytes = sizeof(MshRow) + sizeof(Entity);
    const auto rowBudget = temporaryLimit / rowBytes;
    if (nodeCount > rowBudget || cellCount > rowBudget - nodeCount)
        throw Failure{Reason::ResourceLimit, "msh_index"};

    std::vector<MshRow> nodes, cells;
    std::vector<Entity> entities;
    std::array<bool, 4> needsDefault{};
    std::array<int, 4> defaultTags{};
    const auto fullyClassified = [](Classification value) {
        return value.dim >= 0 && value.tag > 0;
    };
    nodes.reserve(static_cast<std::size_t>(nodeCount));
    cells.reserve(static_cast<std::size_t>(cellCount));
    entities.reserve(static_cast<std::size_t>(nodeCount + cellCount));
    auto registerEntity = [&](Classification value, int inferredDimension, Index id, bool node) {
        const char* field = node ? "msh_node_entity" : "msh_cell_entity";
        if (!physicalNames) {
            const auto legacy = legacyMshEntity(value);
            if (legacy.tag <= 0 || (!node && legacy.dimension != inferredDimension))
                throw Failure{Reason::InvalidReference, field, id};
            entities.push_back(legacy);
        } else {
            const auto dimension = value.dim >= 0 ? value.dim : inferredDimension;
            if (!node && dimension != inferredDimension)
                throw Failure{Reason::InvalidReference, field, id};
            if (fullyClassified(value))
                entities.push_back({dimension, value.tag});
            else
                needsDefault[static_cast<std::size_t>(dimension)] = true;
        }
    };
    for (Index id = 0; id < mesh.nodeCount(); ++id)
        registerEntity(mesh.nodeClass(id), 3, id, true);
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        const auto& cell = mesh.cell(id);
        registerEntity(cell.onEntity, formatIds(cell.type).dimension, id, false);
    }
    std::sort(entities.begin(), entities.end());
    entities.erase(std::unique(entities.begin(), entities.end()), entities.end());
    if (physicalNames) {
        for (int dimension = 0; dimension < 4; ++dimension) {
            if (!needsDefault[static_cast<std::size_t>(dimension)]) continue;
            auto entry = std::lower_bound(entities.begin(), entities.end(), Entity{dimension, 1});
            int firstFree = 1;
            while (entry != entities.end() && *entry == Entity{dimension, firstFree}) {
                if (firstFree == (std::numeric_limits<int>::max)())
                    throw Failure{Reason::ResourceLimit, "msh_entity_tags"};
                ++firstFree;
                ++entry;
            }
            defaultTags[static_cast<std::size_t>(dimension)] = firstFree;
            entities.insert(entry, {dimension, firstFree});
        }
    }
    auto entityFor = [&](Classification value, int inferredDimension) {
        if (!physicalNames) return legacyMshEntity(value);
        const auto dimension = value.dim >= 0 ? value.dim : inferredDimension;
        return Entity{dimension, fullyClassified(value)
            ? value.tag : defaultTags[static_cast<std::size_t>(dimension)]};
    };
    auto isPhysical = [&](Entity value) {
        return physicalNames && value.tag != defaultTags[static_cast<std::size_t>(value.dimension)];
    };

    std::vector<MshBounds> bounds;
    if (physicalNames) {
        const auto available = temporaryLimit - (nodeCount + cellCount) * rowBytes;
        if (entities.size() > available / sizeof(MshBounds))
            throw Failure{Reason::ResourceLimit, "msh_entity_bounds"};
        bounds.resize(entities.size());
    }
    auto entityBounds = [&](Entity value) -> MshBounds& {
        const auto index = std::lower_bound(entities.begin(), entities.end(), value) - entities.begin();
        return bounds[static_cast<std::size_t>(index)];
    };
    for (Index id = 0; id < mesh.nodeCount(); ++id) {
        const auto entity = entityFor(mesh.nodeClass(id), 3);
        nodes.push_back({entity, 0, id});
        if (physicalNames) entityBounds(entity).add(mesh.node(id), entity.dimension);
    }
    for (Index id = 0; id < mesh.cellCount(); ++id) {
        const auto& cell = mesh.cell(id);
        const auto ids = formatIds(cell.type);
        const auto entity = entityFor(cell.onEntity, ids.dimension);
        cells.push_back({entity, ids.msh, id});
        if (physicalNames) {
            auto& box = entityBounds(entity);
            const auto* connectivity = mesh.cellNodes(id);
            const auto width = mesh::nodesPerCell(cell.type);
            for (int i = 0; i < width; ++i) box.add(mesh.node(connectivity[i]), entity.dimension);
        }
    }
    std::sort(nodes.begin(), nodes.end());
    std::sort(cells.begin(), cells.end());
    if (physicalNames) {
        read.field("msh_physical_names");
        read.match(static_cast<std::uint64_t>(std::count_if(entities.begin(), entities.end(), isPhysical)));
        read.endRecord();
        constexpr std::array<std::string_view, 4> types{"VERTEX", "EDGE", "FACE", "BODY"};
        for (const auto entity : entities) {
            if (!isPhysical(entity)) continue;
            read.match(entity.dimension);
            read.match(entity.tag);
            std::string expected = "\"CAD_";
            expected += types[static_cast<std::size_t>(entity.dimension)];
            expected += '_' + std::to_string(entity.tag) + '"';
            read.matchText(expected);
            read.endRecord();
        }
        read.expect("$EndPhysicalNames");
        read.endRecord();
        read.field("msh_entities");
        read.expect("$Entities");
        read.endRecord();
    }

    read.field("msh_entities");
    std::array<std::uint64_t, 4> perDimension{};
    for (const auto& entity : entities)
        ++perDimension[static_cast<std::size_t>(entity.dimension)];
    for (auto count : perDimension) read.match(count);
    read.endRecord();
    auto matchPoint = [&](const Vec3& value) {
        read.matchCoordinate(value.x);
        read.matchCoordinate(value.y);
        read.matchCoordinate(value.z);
    };
    for (std::size_t i = 0; i < entities.size(); ++i) {
        const auto entity = entities[i];
        read.field("msh_entities");
        read.match(entity.tag);
        if (physicalNames) {
            read.field("msh_entity_bounds");
            matchPoint(bounds[i].lower);
            if (entity.dimension != 0) matchPoint(bounds[i].upper);
        } else {
            const int coordinates = entity.dimension == 0 ? 3 : 6;
            for (int index = 0; index < coordinates; ++index) read.match(0.0);
        }
        read.field("msh_entity_physical");
        read.match(isPhysical(entity) ? 1 : 0);
        if (isPhysical(entity)) read.match(entity.tag);
        read.field("msh_entities");
        if (entity.dimension != 0) read.match(0); // No bounding entities.
        read.endRecord();
    }
    read.expect("$EndEntities");
    read.endRecord();

    const auto countBlocks = [](std::span<const MshRow> rows) {
        return visitBlocks(rows, [](std::span<const MshRow>) {});
    };
    read.field("msh_nodes");
    read.expect("$Nodes");
    read.endRecord();
    read.match(countBlocks(nodes));
    read.match(nodeCount);
    read.match(std::uint64_t{physicalNames && nodeCount == 0 ? 0U : 1U});
    read.match(nodeCount);
    read.endRecord();
    visitBlocks(nodes, [&](std::span<const MshRow> block) {
        const auto& first = block.front();
        read.field("msh_node_entity", first.id);
        read.match(first.entity.dimension);
        read.match(first.entity.tag);
        read.match(0); // Nonparametric coordinates.
        read.match(static_cast<std::uint64_t>(block.size()));
        read.endRecord();
        for (const auto& row : block) {
            read.field("node_id", row.id);
            read.match(row.id + 1);
            read.endRecord();
        }
        for (const auto& row : block) {
            verifyPoint(read, mesh.node(row.id), row.id);
            ++out.nodesChecked;
            ++out.nodeClassificationsChecked;
            const auto source = mesh.nodeClass(row.id);
            if (physicalNames ? !fullyClassified(source) : source.dim < 0 || source.tag < 0)
                ++out.defaultedNodeClassifications;
        }
    });
    read.field("msh_nodes");
    read.expect("$EndNodes");
    read.endRecord();

    read.field("msh_elements");
    read.expect("$Elements");
    read.endRecord();
    read.match(countBlocks(cells));
    read.match(cellCount);
    read.match(std::uint64_t{physicalNames && cellCount == 0 ? 0U : 1U});
    read.match(cellCount);
    read.endRecord();
    std::uint64_t elementId = 1;
    visitBlocks(cells, [&](std::span<const MshRow> block) {
        const auto& first = block.front();
        read.field("msh_element_entity", first.id);
        read.match(first.entity.dimension);
        read.match(first.entity.tag);
        read.field("cell_type", first.id);
        read.match(first.type);
        read.match(static_cast<std::uint64_t>(block.size()));
        read.endRecord();
        for (const auto& row : block) {
            read.field("cell_id", row.id);
            read.match(elementId++);
            read.field("connectivity", row.id);
            const auto& cell = mesh.cell(row.id);
            const auto* connectivity = mesh.cellNodes(row.id);
            const auto width = static_cast<std::size_t>(mesh::nodesPerCell(cell.type));
            for (std::size_t slot = 0; slot < width; ++slot)
                read.match(connectivity[mshSlot(cell.type, slot)] + 1);
            read.endRecord();
            ++out.cellsChecked;
            ++out.cellClassificationsChecked;
            if (physicalNames ? !fullyClassified(cell.onEntity)
                              : cell.onEntity.dim < 0 || cell.onEntity.tag < 0)
                ++out.defaultedCellClassifications;
        }
    });
    read.field("msh_elements");
    read.expect("$EndElements");
    read.endRecord();
}
} // namespace

ExchangeVerificationOutcome verifyMeshExchange(
    const Mesh& reference, const std::filesystem::path& path, ExchangeFormat format,
    const ExchangeVerificationLimits& limits) noexcept {
    ExchangeVerificationOutcome out;
    try {
        if (path.empty() || (format != ExchangeFormat::Vtk && format != ExchangeFormat::Msh) ||
            (limits.volumeOnly && format != ExchangeFormat::Vtk))
            throw Failure{Reason::InvalidRequest, "format_or_path"};
        std::error_code error;
        const auto fileBytes = std::filesystem::file_size(path, error);
        if (error) throw Failure{Reason::IoError, "file"};
        if (fileBytes > limits.maximumBytes)
            throw Failure{Reason::ResourceLimit, "file"};
        out.bytes = static_cast<std::uint64_t>(fileBytes);
        if (static_cast<std::uint64_t>(reference.nodeCount()) > limits.maximumNodes ||
            static_cast<std::uint64_t>(reference.cellCount()) > limits.maximumCells)
            throw Failure{Reason::ResourceLimit, "reference_counts"};
        validateReference(reference);
        Reader reader(path, limits.maximumBytes);
        if (format == ExchangeFormat::Vtk) verifyVtk(reference, reader, limits.volumeOnly, out);
        else verifyMsh(reference, reader, limits, out);
        reader.finish();
        if (reader.consumed() != fileBytes) throw Failure{Reason::IoError, "file_size_changed"};
        out.completed = true;
        out.reason = Reason::None;
    } catch (const Failure& failure) {
        out.reason = failure.reason;
        out.issueField = failure.field;
        out.issueRecord = failure.record;
    } catch (const std::bad_alloc&) {
        out.reason = Reason::AllocationFailed;
    } catch (...) {
        out.reason = Reason::InternalError;
    }
    return out;
}

ExchangeVerificationOutcome verifyMeshExchange(
    const Mesh& reference, const std::filesystem::path& path,
    const ExchangeVerificationLimits& limits) noexcept {
    ExchangeVerificationOutcome out;
    out.issueField = "file_extension";
    try {
        const auto suffix = path.extension().native();
        const auto matches = [&](std::string_view lower) {
            if (suffix.size() != lower.size()) return false;
            for (std::size_t i = 0; i < lower.size(); ++i) {
                const char c = lower[i];
                if (suffix[i] != c && (c == '.' || suffix[i] != c - 'a' + 'A')) return false;
            }
            return true;
        };
        if (matches(".vtk")) return verifyMeshExchange(reference, path, ExchangeFormat::Vtk, limits);
        if (matches(".msh")) return verifyMeshExchange(reference, path, ExchangeFormat::Msh, limits);
        out.reason = Reason::InvalidRequest;
    } catch (const std::bad_alloc&) {
        out.reason = Reason::AllocationFailed;
    } catch (...) {
        out.reason = Reason::InternalError;
    }
    return out;
}

const char* exchangeVerificationReasonName(ExchangeVerificationReason reason) noexcept {
    switch (reason) {
        case Reason::None: return "none";
        case Reason::InvalidRequest: return "invalid_request";
        case Reason::InvalidReference: return "invalid_reference";
        case Reason::IoError: return "io_error";
        case Reason::Truncated: return "truncated";
        case Reason::Malformed: return "malformed";
        case Reason::MeshMismatch: return "mesh_mismatch";
        case Reason::ResourceLimit: return "resource_limit";
        case Reason::AllocationFailed: return "allocation_failed";
        case Reason::InternalError: return "internal_error";
    }
    return "internal_error";
}
} // namespace paacs::io
