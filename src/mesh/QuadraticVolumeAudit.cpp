// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/mesh/QuadraticVolumeAudit.hpp"
#include "paacs/algo/Hex27Mesher.hpp"
#include "paacs/algo/Tet10FastCertificate.hpp"
#include "paacs/algo/Tet10JacobianCertificate.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

namespace paacs::mesh {
namespace {

enum class NodeRole : std::uint8_t { Unused, Corner, Edge, Face, Interior };

using FaceKey = std::array<Index, 4>;

struct NodeUse {
    FaceKey entity{};
    NodeRole role = NodeRole::Unused;
};

struct EdgeUse {
    std::array<Index, 2> corners;
    Index midpoint, cell;
    std::uint8_t dimension;
};

struct FaceUse {
    FaceKey corners;
    Index opposite, centre, cell;
    int orientation;
    bool boundary;
};

struct Cancelled {};

void poll(const QuadraticVolumeAuditLimits& limits) {
    if (limits.cancellation && limits.cancellation->load(std::memory_order_relaxed))
        throw Cancelled{};
}

void failure(QuadraticVolumeAudit& out, Index cell) {
    if (out.firstFailingCell == kInvalidIndex || cell < out.firstFailingCell)
        out.firstFailingCell = cell;
}

const topo::ElementTraits* quadraticTraits(CellType type) noexcept {
    switch (type) {
        case CellType::Line3: return &topo::traits(topo::ElementType::Segment3);
        case CellType::Tri6: return &topo::traits(topo::ElementType::Tri6);
        case CellType::Quad9: return &topo::traits(topo::ElementType::Quad9);
        case CellType::Tet10: return &topo::traits(topo::ElementType::Tet10);
        case CellType::Hex27: return &topo::traits(topo::ElementType::Hex27);
        default: return nullptr;
    }
}

bool validClassification(Classification value, unsigned dimension) {
    return (value.dim == -1 && value.tag == -1) ||
           (value.dim == static_cast<int>(dimension) && value.tag >= 0);
}

bool finitePoint(const Vec3& point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
}

bool consume(std::uint64_t& remaining, std::uint64_t count, std::uint64_t width = 1) {
    if (count > remaining / width) return false;
    remaining -= count * width;
    return true;
}

bool validConnectivity(const Mesh& mesh, const Cell& cell, Index cellId, unsigned width) {
    if (cell.first < 0 || width > mesh.connectivityCount() - cell.first) return false;
    const auto* ids = mesh.cellNodes(cellId);
    std::array<Index, kMaximumCellNodes> sorted{};
    std::copy_n(ids, width, sorted.begin());
    std::sort(sorted.begin(), sorted.begin() + width);
    return sorted[0] >= 0 && sorted[width - 1] < mesh.nodeCount() &&
           std::adjacent_find(sorted.begin(), sorted.begin() + width) == sorted.begin() + width;
}

void bindNode(std::vector<NodeUse>& roles, QuadraticVolumeAudit& out, Index node,
              NodeRole role, const FaceKey& entity, Index cell) {
    auto& previous = roles[static_cast<std::size_t>(node)];
    if (previous.role == NodeRole::Unused) {
        previous = {entity, role};
    } else if (previous.role != role || previous.entity != entity) {
        ++out.nonconformingNodes;
        failure(out, cell);
    }
}

void collectFace(FaceKey corners, unsigned count, Index centre, Index cell, bool boundary,
                 std::vector<NodeUse>& roles, std::vector<FaceUse>& faces,
                 QuadraticVolumeAudit& out) {
    // A quad requires the same cycle up to rotation and reversal. Sorting
    // the key identifies the corner set, and the opposite of the least
    // corner distinguishes all three possible undirected quad cycles.
    const auto first = static_cast<unsigned>(
        std::min_element(corners.begin(), corners.begin() + count) - corners.begin());
    const Index next = corners[(first + 1) % count], previous = corners[(first + count - 1) % count];
    const Index opposite = count == 4 ? corners[(first + 2) % count] : kInvalidIndex;
    if (count == 4)
        std::sort(corners.begin(), corners.end());
    else
        std::sort(corners.begin(), corners.begin() + 3);
    faces.push_back({corners, opposite, centre, cell, next < previous ? 1 : -1, boundary});
    if (centre != kInvalidIndex)
        bindNode(roles, out, centre, NodeRole::Face, corners, cell);
}

void collectIncidences(const Index* ids, const topo::ElementTraits& traits, Index cell,
                      std::vector<NodeUse>& roles, std::vector<EdgeUse>& edges,
                      std::vector<FaceUse>& faces, QuadraticVolumeAudit& out) {
    for (unsigned k = 0; k < traits.cornerCount; ++k)
        bindNode(roles, out, ids[k], NodeRole::Corner, {}, cell);

    for (unsigned k = 0; k < traits.edgeCount; ++k) {
        const auto edge = traits.edges[k];
        const auto [lo, hi] = std::minmax(ids[edge.a], ids[edge.b]);
        const auto midpoint = ids[traits.cornerCount + k];
        edges.push_back({{lo, hi}, midpoint, cell, traits.dimension});
        bindNode(roles, out, midpoint, NodeRole::Edge, {lo, hi}, cell);
    }

    if (traits.dimension == 2) {
        FaceKey corners{};
        std::copy_n(ids, traits.cornerCount, corners.begin());
        const Index centre = traits.type == topo::ElementType::Quad9 ? ids[8] : kInvalidIndex;
        collectFace(corners, traits.cornerCount, centre, cell, true, roles, faces, out);
    }

    for (unsigned k = 0; k < traits.faceCount; ++k) {
        const auto face = traits.faces[k];
        FaceKey corners{};
        for (unsigned j = 0; j < face.n; ++j)
            corners[j] = ids[face.v[j]];
        Index centre = kInvalidIndex;
        if (traits.type == topo::ElementType::Hex27) {
            const auto& order = topo::detail::kHex27CenterFaces;
            const auto found = std::find(order.begin(), order.end(), k);
            centre = ids[20 + (found - order.begin())];
        }
        collectFace(corners, face.n, centre, cell, false, roles, faces, out);
    }

    if (traits.type == topo::ElementType::Hex27)
        bindNode(roles, out, ids[26], NodeRole::Interior, {cell}, cell);
}

bool positiveTet10(const Mesh& mesh, const Index* ids) {
    std::array<Vec3, 10> points{};
    std::transform(ids, ids + points.size(), points.begin(), [&](Index i) { return mesh.node(i); });
    if (algo::positiveTet10JacobianFast(points)) return true;
    const algo::Tet10CertificatePolicy policy{
        .maxDepth = 6, .maxVisitedSubcells = 1024, .maxCoefficientTests = 20'480,
        .maxWorkUnits = 1'000'000
    };
    const auto result = algo::certifyTet10Jacobian(points, policy);
    if (result.status == algo::Tet10CertificateStatus::AllocationFailed) throw std::bad_alloc{};
    return result.status == algo::Tet10CertificateStatus::Certified;
}

bool positiveHex27(const Mesh& mesh, const Index* ids) {
    std::array<Vec3, 27> points{};
    std::transform(ids, ids + points.size(), points.begin(), [&](Index i) { return mesh.node(i); });
    return algo::positiveHex27Jacobian(points);
}

void auditEdges(std::vector<EdgeUse>& edges, const QuadraticVolumeAuditLimits& limits,
                QuadraticVolumeAudit& out) {
    std::sort(edges.begin(), edges.end(), [](const EdgeUse& a, const EdgeUse& b) {
        return a.corners < b.corners;
    });
    for (std::size_t i = 0; i < edges.size();) {
        poll(limits);
        std::size_t j = i;
        std::uint64_t volumeUses = 0, surfaceUses = 0, featureUses = 0;
        bool sameMidpoint = true;
        Index firstCell = edges[i].cell;
        do {
            const auto& edge = edges[j];
            volumeUses += edge.dimension == 3;
            surfaceUses += edge.dimension == 2;
            featureUses += edge.dimension == 1;
            sameMidpoint &= edge.midpoint == edges[i].midpoint;
            firstCell = std::min(firstCell, edge.cell);
            ++j;
        } while (j < edges.size() && edges[j].corners == edges[i].corners);
        if (!sameMidpoint || volumeUses == 0 ||
            (surfaceUses != 0 && surfaceUses != 2) || featureUses > 1) {
            ++out.nonconformingEdges;
            failure(out, firstCell);
        }
        i = j;
    }
}

void auditFaces(std::vector<FaceUse>& faces, const QuadraticVolumeAuditLimits& limits,
                QuadraticVolumeAudit& out) {
    std::sort(faces.begin(), faces.end(), [](const FaceUse& a, const FaceUse& b) {
        return a.corners < b.corners;
    });
    const bool compareBoundary = limits.requireBoundary || limits.requireBoundaryWinding || out.boundaryCells > 0;
    for (std::size_t i = 0; i < faces.size();) {
        poll(limits);
        std::size_t j = i;
        std::uint64_t volumes = 0, boundaries = 0;
        std::int64_t volumeOrientation = 0, boundaryOrientation = 0;
        bool consistent = true;
        Index firstCell = faces[i].cell;
        do {
            const auto& face = faces[j];
            firstCell = std::min(firstCell, face.cell);
            consistent &= face.opposite == faces[i].opposite && face.centre == faces[i].centre;
            if (face.boundary) {
                ++boundaries;
                boundaryOrientation += face.orientation;
            } else {
                ++volumes;
                volumeOrientation += face.orientation;
            }
            ++j;
        } while (j < faces.size() && faces[j].corners == faces[i].corners);

        const bool duplicate = boundaries > 1;
        const bool missing = compareBoundary && volumes == 1 && boundaries == 0;
        const bool unexpected = boundaries > 0 && volumes != 1;
        const bool nonmanifold = volumes > 2;
        const bool badOrientation = volumes == 2 && volumeOrientation != 0;
        const bool badBoundaryOrientation = limits.requireBoundaryWinding &&
            volumes == 1 && boundaries == 1 && volumeOrientation != boundaryOrientation;
        out.exteriorFaces += volumes == 1;
        out.interiorFaces += volumes == 2;
        out.duplicateBoundary += duplicate;
        out.missingBoundary += missing;
        out.unexpectedBoundary += unexpected;
        out.nonmanifoldFaces += nonmanifold;
        out.inconsistentOrientation += badOrientation;
        out.inconsistentBoundaryOrientation += badBoundaryOrientation;
        out.nonconformingFaces += !consistent;
        if (!consistent || duplicate || missing || unexpected || nonmanifold ||
            badOrientation || badBoundaryOrientation)
            failure(out, firstCell);
        i = j;
    }
}

} // namespace

QuadraticVolumeAudit auditQuadraticVolume(const Mesh& mesh,
                                         const QuadraticVolumeAuditLimits& limits) noexcept {
    QuadraticVolumeAudit out;
    try {
        poll(limits);
        std::uint64_t edgeCount = 0, faceCount = 0;
        auto incidences = limits.maximumIncidences;
        for (Index i = 0; i < mesh.cellCount(); ++i) {
            if (i % 1024 == 0) poll(limits);
            const auto* traits = quadraticTraits(mesh.cell(i).type);
            if (!traits) {
                ++out.unsupportedCells;
                failure(out, i);
                continue;
            }
            const unsigned faces = traits->dimension == 2 ? 1 : traits->faceCount;
            if (!consume(incidences, traits->edgeCount + faces)) {
                out.budgetExceeded = true;
                return out;
            }
            edgeCount += traits->edgeCount;
            faceCount += faces;
            out.tet10 += traits->type == topo::ElementType::Tet10;
            out.hex27 += traits->type == topo::ElementType::Hex27;
            out.boundaryCells += traits->dimension == 2;
        }
        const auto memoryLimit = std::min<std::uint64_t>(
            limits.maximumTemporaryBytes, std::numeric_limits<std::size_t>::max());
        auto bytes = memoryLimit;
        if (out.tet10 + out.hex27 > limits.maximumJacobianChecks ||
            !consume(bytes, static_cast<std::uint64_t>(mesh.nodeCount()), sizeof(NodeUse)) ||
            !consume(bytes, edgeCount, sizeof(EdgeUse)) || !consume(bytes, faceCount, sizeof(FaceUse))) {
            out.budgetExceeded = true;
            return out;
        }
        out.temporaryBytes = memoryLimit - bytes;
        std::vector<NodeUse> roles(static_cast<std::size_t>(mesh.nodeCount()));
        std::vector<EdgeUse> edges;
        std::vector<FaceUse> faces;
        edges.reserve(static_cast<std::size_t>(edgeCount));
        faces.reserve(static_cast<std::size_t>(faceCount));
        for (Index i = 0; i < mesh.nodeCount(); ++i) {
            if (i % 1024 == 0) poll(limits);
            const auto c = mesh.nodeClass(i);
            out.nonfiniteNodes += !finitePoint(mesh.node(i));
            out.invalidClassification += !((c.dim == -1 && c.tag == -1) ||
                (c.dim >= 0 && c.dim <= 3 && c.tag >= 0));
        }

        for (Index i = 0; i < mesh.cellCount(); ++i) {
            poll(limits);
            const auto& cell = mesh.cell(i);
            const auto* traits = quadraticTraits(cell.type);
            if (!traits) continue;
            if (!validClassification(cell.onEntity, traits->dimension)) {
                ++out.invalidClassification;
                failure(out, i);
            }
            if (!validConnectivity(mesh, cell, i, traits->nodeCount)) {
                ++out.invalidConnectivity;
                failure(out, i);
                continue;
            }
            const auto* ids = mesh.cellNodes(i);
            collectIncidences(ids, *traits, i, roles, edges, faces, out);
            if (cell.type == CellType::Tet10) {
                if (positiveTet10(mesh, ids)) ++out.certifiedCells;
                else {
                    ++out.uncertifiedTet10;
                    failure(out, i);
                }
            } else if (cell.type == CellType::Hex27) {
                if (positiveHex27(mesh, ids)) ++out.certifiedCells;
                else {
                    ++out.uncertifiedHex27;
                    failure(out, i);
                }
            }
        }
        for (const auto& node : roles) out.unusedNodes += node.role == NodeRole::Unused;
        poll(limits);
        auditEdges(edges, limits, out);
        auditFaces(faces, limits, out);
        poll(limits);
        out.complete = true;
        out.valid = (out.tet10 + out.hex27 > 0) && out.certifiedCells == out.tet10 + out.hex27 &&
            out.firstFailingCell == kInvalidIndex && !out.invalidClassification &&
            !out.nonfiniteNodes && !out.unusedNodes;
    } catch (const Cancelled&) {
        out.cancelled = true;
    } catch (const std::bad_alloc&) {
        out.allocationFailed = true;
    } catch (const std::length_error&) {
        out.budgetExceeded = true;
    } catch (...) {
        // An unexpected failure cannot validate the input.
    }
    return out;
}
} // namespace paacs::mesh
