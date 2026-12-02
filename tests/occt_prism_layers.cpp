// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctPrismLayerMesher.hpp"
#include "paacs/mesh/MeshAudit.hpp"
#include "paacs/predicates/Predicates.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

using namespace paacs;

namespace {

using Reason = geo::OcctPrismLayerReason;
using Type = mesh::CellType;

void require(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

geo::NativeCadImportOutcome imported(const std::filesystem::path& file) {
    auto result = geo::importOcctCad(file, {});
    require(result.imported() && result.model->solids().size() == 1, "single-solid fixture import");
    return result;
}

std::vector<int> wallTags(const geo::OcctModel& model) {
    std::vector<int> tags;
    for (const auto tag : model.solids().front()->boundaryFaceTags())
        if (model.face(tag)->kind() != geo::SurfaceKind::Plane)
            tags.push_back(tag);
    return tags;
}

int winding(std::array<Index, 3> face) {
    return ((face[0] > face[1]) + (face[0] > face[2]) + (face[1] > face[2])) % 2 ? -1 : 1;
}

void checkConnectivity(const geo::OcctModel& model, const mesh::Mesh& mesh,
                       const geo::OcctPrismLayerOptions& options,
                       const geo::OcctPrismLayerOutcome& report) {
    struct Use { unsigned tets = 0, wedges = 0; int winding = 0; };
    std::map<std::array<Index, 3>, Use> uses;
    const auto faceUse = [&](std::array<Index, 3> face, bool tet) {
        const auto direction = winding(face);
        std::sort(face.begin(), face.end());
        auto& use = uses[face];
        use.winding += direction;
        if (tet)
            ++use.tets;
        else
            ++use.wedges;
    };
    const auto body = model.solids().front();
    const auto faces = body->boundaryFaceTags();
    std::set<int> boundaryTags;
    std::set<std::array<Index, 3>> wallTriangles;
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        const auto& cell = mesh.cell(i);
        const auto* ids = mesh.cellNodes(i);
        if (cell.type == Type::Tet4) {
            require(cell.onEntity == mesh::Classification{3, body->tag()}, "Tet4 original body tag");
            require(predicates::orient3d(mesh.node(ids[0]), mesh.node(ids[1]), mesh.node(ids[2]),
                                        mesh.node(ids[3])) == predicates::Sign::Positive, "Tet4 orientation");
            faceUse({ids[0], ids[2], ids[1]}, true);
            faceUse({ids[0], ids[1], ids[3]}, true);
            faceUse({ids[1], ids[2], ids[3]}, true);
            faceUse({ids[2], ids[0], ids[3]}, true);
        } else if (cell.type == Type::Prism6) {
            require(cell.onEntity == mesh::Classification{3, body->tag()}, "Prism6 original body tag");
            faceUse({ids[0], ids[2], ids[1]}, false);
            faceUse({ids[3], ids[4], ids[5]}, false);
        } else {
            require((cell.type == Type::Tri3 || cell.type == Type::Quad4) && cell.onEntity.dim == 2,
                    "classified exterior facets");
            boundaryTags.insert(cell.onEntity.tag);
            if (cell.type == Type::Tri3 && std::ranges::find(options.wallFaceTags, cell.onEntity.tag) !=
                options.wallFaceTags.end()) {
                std::array triangle{ids[0], ids[1], ids[2]};
                std::sort(triangle.begin(), triangle.end());
                wallTriangles.insert(triangle);
            }
        }
    }
    require(boundaryTags == std::set<int>(faces.begin(), faces.end()), "original wall and cap face tags");
    std::uint64_t shared = 0;
    for (const auto& [ids, use] : uses) {
        (void)ids;
        if (use.tets && use.wedges) {
            require(use.winding == 0 && use.tets == 1 && use.wedges == 1, "one oppositely wound core interface");
            ++shared;
        }
    }
    require(shared == report.interfaceTriangles && shared > 0, "reported exact core interface count");
    require(report.tet4 == static_cast<std::uint64_t>(mesh.countCells(Type::Tet4)) && report.tet4 > 0 &&
            report.prism6 == static_cast<std::uint64_t>(mesh.countCells(Type::Prism6)) &&
            report.prism6 == shared * options.layers,
            "hybrid inventory follows wall layer count");
    require(wallTriangles.size() == shared, "outer wall triangle inventory matches the shared core");
    for (Index i = 0; i < mesh.cellCount(); ++i) {
        if (mesh.cell(i).type != Type::Prism6)
            continue;
        const auto* ids = mesh.cellNodes(i);
        std::array triangle{ids[0], ids[1], ids[2]};
        std::sort(triangle.begin(), triangle.end());
        if (wallTriangles.erase(triangle)) {
            for (int corner = 0; corner < 3; ++corner) {
                const auto height = (mesh.node(ids[corner]) - mesh.node(ids[corner + 3])).norm();
                require(std::abs(height - options.firstLayerThickness) <= 1e-9,
                        "first-layer height measured on the emitted Prism6");
            }
        }
    }
    require(wallTriangles.empty(), "every selected wall triangle starts a prism column");
}

void checkPatches(const geo::OcctPrismLayerOptions& options, const geo::OcctPrismLayerOutcome& report) {
    require(options.wallFaceTags.size() == report.patches.size(), "every selected patch was measured");
    double total = 0, height = options.firstLayerThickness;
    for (unsigned i = 0; i < options.layers; ++i) {
        total += height;
        height *= options.growthRatio;
    }
    const auto near = [](double a, double b) { return std::abs(a - b) <= 1e-9; };
    const double measuredGrowth = options.layers > 1 ? options.growthRatio : 1;
    for (std::size_t i = 0; i < report.patches.size(); ++i) {
        const auto& measured = report.patches[i];
        require(measured.faceTag == options.wallFaceTags[i] && measured.layers == options.layers &&
            near(measured.minimumFirstLayerThickness, options.firstLayerThickness) &&
            near(measured.maximumFirstLayerThickness, options.firstLayerThickness) &&
            near(measured.minimumGrowth, measuredGrowth) && near(measured.maximumGrowth, measuredGrowth) &&
            near(measured.minimumTotalThickness, total) && near(measured.maximumTotalThickness, total),
            "achieved first height, growth and thickness by original wall tag");
    }
}

mesh::Mesh checkSuccess(const geo::OcctModel& model, const geo::OcctPrismLayerOptions& options,
                        std::uint32_t expectedLayers = 0) {
    mesh::Mesh mesh;
    const auto report = geo::meshOcctPrismLayers(model, options, mesh);
    require(report.published && !report.destinationUnchanged, geo::occtPrismLayerReasonName(report.reason));
    require(report.audit.valid && report.exteriorEmbedded && report.quality.valid && report.minimumPrismJacobianBound > 0 &&
            report.relativeVolumeError <= options.maximumRelativeVolumeError,
            "published positive audited hybrid volume within CAD volume tolerance");
    auto achieved = options;
    if (expectedLayers)
        achieved.layers = expectedLayers;
    require(report.requestedLayers == options.layers && report.layersReduced == (achieved.layers < options.layers),
            "reported requested count and common reduction");
    checkConnectivity(model, mesh, achieved, report);
    checkPatches(achieved, report);
    return mesh;
}

void checkRefusal(const geo::OcctModel& model, const geo::OcctPrismLayerOptions& options,
                  Reason reason, mesh::Mesh& mesh) {
    const auto before = mesh::meshHash(mesh);
    const auto report = geo::meshOcctPrismLayers(model, options, mesh);
    require(!report.published && report.destinationUnchanged && report.reason == reason &&
            report.requestedLayers == options.layers && !report.layersReduced,
            geo::occtPrismLayerReasonName(report.reason));
    require(mesh::meshHash(mesh) == before, "refusal retained existing mesh");
}

} // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 2, "pass the fixture directory");
        const std::filesystem::path data = argv[1];
        const auto cylinder = imported(data / "cad/cylinder.step");
        geo::OcctPrismLayerOptions options;
        options.wallFaceTags = wallTags(*cylinder.model);
        options.targetSize = .6;
        options.firstLayerThickness = .04;
        options.layers = 3;
        auto mesh = checkSuccess(*cylinder.model, options);
        auto repeat = options;
        repeat.threads = 3;
        repeat.fitLayersToGap = true;
        require(mesh::meshHash(checkSuccess(*cylinder.model, repeat)) == mesh::meshHash(mesh),
                "deterministic mesh across worker counts");

        auto invalid = options;
        for (const auto tag : cylinder.model->solids().front()->boundaryFaceTags()) {
            if (cylinder.model->face(tag)->kind() == geo::SurfaceKind::Plane) {
                invalid.wallFaceTags = {tag};
                break;
            }
        }
        checkRefusal(*cylinder.model, invalid, Reason::UnsupportedWallFace, mesh);
        invalid = options;
        invalid.maximumWork = 1;
        checkRefusal(*cylinder.model, invalid, Reason::BudgetExceeded, mesh);
        invalid = options;
        std::atomic<bool> cancel = true;
        invalid.cancellation = &cancel;
        checkRefusal(*cylinder.model, invalid, Reason::Cancelled, mesh);

        const auto tube = imported(data / "curved-reference/tube_thin_wall.step");
        options.wallFaceTags = wallTags(*tube.model);
        require(options.wallFaceTags.size() == 2, "owned annulus has two walls");
        const auto a = tube.model->surfaceDescriptor(options.wallFaceTags[0])->radius;
        const auto b = tube.model->surfaceDescriptor(options.wallFaceTags[1])->radius;
        const double gap = std::abs(a - b);
        options.targetSize = std::max(a, b) * .5;
        options.firstLayerThickness = gap * .04;
        checkSuccess(*tube.model, options);
        auto singleWall = options;
        singleWall.wallFaceTags.resize(1);
        singleWall.fitLayersToGap = true;
        checkSuccess(*tube.model, singleWall);
        invalid = options;
        invalid.firstLayerThickness = gap * .2;
        checkRefusal(*tube.model, invalid, Reason::LayersConsumeCore, mesh);

        auto fit = invalid;
        fit.fitLayersToGap = true;
        const auto reduced = checkSuccess(*tube.model, fit, 2);
        auto twoLayers = invalid;
        twoLayers.layers = 2;
        require(mesh::meshHash(reduced) == mesh::meshHash(checkSuccess(*tube.model, twoLayers)),
                "fit retains exactly the requested schedule prefix on both walls");
        fit.firstLayerThickness = gap * .35;
        checkSuccess(*tube.model, fit, 1);
        fit.firstLayerThickness = gap * .51;
        checkRefusal(*tube.model, fit, Reason::LayersConsumeCore, mesh);

        const auto elbow = imported(data / "curved-reference/elbow.step");
        options.wallFaceTags = wallTags(*elbow.model);
        require(options.wallFaceTags.size() == 1, "owned elbow has one toroidal wall");
        const auto radius = elbow.model->surfaceDescriptor(options.wallFaceTags.front())->radius;
        options.targetSize = radius * .6;
        options.firstLayerThickness = radius * .03;
        checkSuccess(*elbow.model, options);
    } catch (const std::exception& error) {
        std::cerr << "occt prism layers: " << error.what() << '\n';
        return 1;
    }
}
