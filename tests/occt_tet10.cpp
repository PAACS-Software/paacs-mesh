// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/algo/Tet10FastCertificate.hpp"
#include "paacs/algo/Tet10JacobianCertificate.hpp"
#include "paacs/geometry/OcctTet10Mesher.hpp"
#include "paacs/mesh/MeshAudit.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <span>
#include <stdexcept>

using namespace paacs;
using Type = mesh::CellType;
using Geometry = geo::NativeCadTet10Geometry;

namespace {

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

void checkPublication(const geo::NativeCadMeshOutcome& outcome) {
    if (!outcome.published) {
        std::cerr << geo::nativeCadMeshReasonName(outcome.reason) << ' '
                  << (outcome.tet10 ? outcome.tet10->diagnostic : "(no Tet10 report)")
                  << " at cell " << (outcome.tet10 ? outcome.tet10->failedCell : -1) << '\n';
        throw std::runtime_error("Tet10 publication failed");
    }
    check(!outcome.destinationUnchanged && outcome.audit.valid && outcome.tet10,
          "publication has no valid source audit or elevation report");
}

void checkConnectivity(const geo::OcctModel& model, const mesh::Mesh& linear,
                       const mesh::Mesh& elevated, const geo::NativeCadTet10Report& report) {
    check(elevated.cellCount() == linear.cellCount(), "elevation changed cell count");
    check(elevated.nodeCount() > linear.nodeCount(), "elevation did not insert nodes");
    for (Index i = 0; i < linear.nodeCount(); ++i) {
        check((linear.node(i) - elevated.node(i)).norm2() == 0 &&
              linear.nodeClass(i) == elevated.nodeClass(i), "elevation changed a corner");
    }
    std::map<std::array<Index, 2>, Index> midOf;
    std::set<Index> middles;
    for (Index i = 0; i < linear.cellCount(); ++i) {
        const auto& base = linear.cell(i);
        const auto& next = elevated.cell(i);
        const auto* corners = linear.cellNodes(i);
        const auto* nodes = elevated.cellNodes(i);
        const bool tetrahedron = base.type == Type::Tet4;
        unsigned count = tetrahedron ? 4 : 3;
        const auto& traits = topo::traits(tetrahedron ? topo::ElementType::Tet10 : topo::ElementType::Tri6);
        const std::span<const topo::LocalEdge> edges(traits.edges, traits.edgeCount);
        check(next.type == (tetrahedron ? Type::Tet10 : Type::Tri6) &&
              next.onEntity == base.onEntity && std::equal(corners, corners + count, nodes),
              "family, geometry tag, orientation or canonical corner order changed");
        for (const auto edge : edges) {
            const auto [lo, hi] = std::minmax(corners[edge.a], corners[edge.b]);
            const auto mid = nodes[count++];
            check(mid >= linear.nodeCount() && mid < elevated.nodeCount(), "midside out of range");
            const auto [it, inserted] = midOf.emplace(std::array{lo, hi}, mid);
            check(it->second == mid && (!inserted || middles.insert(mid).second),
                  "midside identity is inconsistent");
            const auto p = linear.node(lo), q = linear.node(hi);
            const Vec3 midpoint{std::midpoint(p.x, q.x), std::midpoint(p.y, q.y), std::midpoint(p.z, q.z)};
            const auto cls = elevated.nodeClass(mid);
            const auto actual = elevated.node(mid);
            if (report.geometry == Geometry::Straight || cls.dim == 3) {
                check((actual - midpoint).norm2() == 0, "straight or interior midside changed");
            } else if (cls.dim == 1) {
                const auto* curve = model.edge(cls.tag);
                check(curve && (actual - curve->closestPoint(actual)).norm() < 1e-6,
                      "curved midside is not on its CAD edge");
            } else {
                const auto* face = model.face(cls.tag);
                Vec2 uv;
                Vec3 mapped;
                check(cls.dim == 2 && face && face->projectPoint(actual, uv, mapped) &&
                      (actual - mapped).norm() < 1e-6, "curved midside is not on its trimmed CAD face");
            }
        }
        if (tetrahedron) {
            std::array<Vec3, 10> points;
            std::transform(nodes, nodes + 10, points.begin(),
                           [&](Index n) { return elevated.node(n); });
            check(algo::positiveTet10JacobianFast(points) ||
                  algo::certifyTet10Jacobian(points, {.maxDepth = 6, .maxVisitedSubcells = 1024,
                      .maxCoefficientTests = 20'480, .maxWorkUnits = 1'000'000}).status ==
                      algo::Tet10CertificateStatus::Certified,
                  "independent complete-Jacobian check failed");
        }
    }
    check(report.certifiedCells == std::uint64_t(linear.countCells(Type::Tet4)) &&
          report.boundaryTriangles == std::uint64_t(linear.countCells(Type::Tri3)) &&
          report.midsideNodes == middles.size() &&
          elevated.nodeCount() == linear.nodeCount() + static_cast<Index>(middles.size()),
          "reported cell and node totals disagree");
}

} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 2, "expected STEP fixture directory argument");
        const std::filesystem::path fixtures(argv[1]);
        const auto box = geo::importOcctCad(fixtures / "box.step");
        const auto cylinder = geo::importOcctCad(fixtures / "cylinder.step");
        const auto assembly = geo::importOcctCad(fixtures / "assembly.step");
        check(box.imported() && cylinder.imported() && assembly.imported(), "STEP fixture import failed");

        auto options = geo::normalNativeCadMeshOptions();
        options.geometry.targetSize = .7;
        options.sizeBoxes.push_back({{.1, .1, .1}, {.3, .3, .3}, .4, 1.4});
        mesh::Mesh linear;
        const auto boxSource = geo::meshNativeCad(*box.model, options, linear);
        check(boxSource.published && boxSource.audit.valid, "sized box Tet4 source failed");
        mesh::Mesh elevated;
        const auto straight = geo::meshNativeCadTet10(*box.model, options, Geometry::Straight, elevated);
        checkPublication(straight);
        checkConnectivity(*box.model, linear, elevated, *straight.tet10);
        check(straight.tet10->projectedMidsideNodes == 0 &&
              straight.tet10->maximumMidsideDisplacement == 0 &&
              straight.tet10->relativeVolumeError <= options.maximumRelativeVolumeError,
              "straight-sided report is inconsistent");

        mesh::Mesh curvedBox;
        const auto sizedCurved = geo::meshNativeCadTet10(*box.model, options, Geometry::Curved, curvedBox);
        checkPublication(sizedCurved);
        checkConnectivity(*box.model, linear, curvedBox, *sizedCurved.tet10);

        const auto original = mesh::meshHash(elevated);
        auto limited = options;
        limited.geometry.maximumNodes = linear.nodeCount();
        const auto rejected = geo::meshNativeCadTet10(*box.model, limited, Geometry::Straight, elevated);
        check(!rejected.published && rejected.destinationUnchanged &&
              rejected.reason == geo::NativeCadMeshReason::BudgetExceeded &&
              mesh::meshHash(elevated) == original, "node limit did not preserve prior destination");

        std::atomic<bool> cancel{true};
        limited = options;
        limited.geometry.cancellation = &cancel;
        const auto cancelled = geo::meshNativeCadTet10(*box.model, limited, Geometry::Curved, elevated);
        check(!cancelled.published && cancelled.reason == geo::NativeCadMeshReason::Cancelled &&
              mesh::meshHash(elevated) == original, "cancellation did not preserve destination");

        const auto unsupported = geo::meshNativeCadTet10(*assembly.model, options, Geometry::Curved, elevated);
        check(!unsupported.published && unsupported.reason == geo::NativeCadMeshReason::UnsupportedBody &&
              mesh::meshHash(elevated) == original, "assembly accepted or changed destination");

        options.sizeBoxes.clear();
        options.useAdvancingInteriorFront = false;
        options.faceSizes.push_back({2, .55, 1.3});
        const auto cylinderSource = geo::meshNativeCad(*cylinder.model, options, linear);
        check(cylinderSource.published && cylinderSource.audit.valid, "native cylinder Tet4 source failed");
        const auto curved = geo::meshNativeCadTet10(*cylinder.model, options, Geometry::Curved, elevated);
        checkPublication(curved);
        checkConnectivity(*cylinder.model, linear, elevated, *curved.tet10);
        check(curved.tet10->projectedMidsideNodes > 0 && curved.tet10->maximumMidsideDisplacement > 1e-8 &&
              curved.tet10->relativeVolumeError < cylinderSource.bodies.front().relativeVolumeError,
              "curved cylinder did not improve volume or snap its midsides");
        std::cout << "Native STEP Tet10 straight and curved checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
