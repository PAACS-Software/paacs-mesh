// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#include "paacs/geometry/OcctMesher.hpp"
#include "paacs/mesh/MeshAudit.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>

using namespace paacs;

namespace {
void expect(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void qualify(const std::filesystem::path& file, geo::CadHexMethod method,
             const std::array<std::uint32_t, 3>& divisions,
             const std::array<double, 3>& ratios) {
    auto cad = geo::importOcctCad(file);
    expect(cad.imported(), "owned STEP fixture import");
    geo::NativeCadMeshOptions options;
    options.elements = algo::PrimitiveElements::HexDominant;
    options.geometry.targetSize = .5;
    options.geometry.threads = 1;
    options.hex.emplace();
    options.hex->method = method;
    options.hex->divisions = divisions;
    options.hex->endToStartRatios = ratios;
    mesh::Mesh output;
    const auto result = geo::meshNativeCad(*cad.model, options, output);
    expect(result.published, geo::nativeCadMeshReasonName(result.reason));
    expect(result.hex && result.hex->actualDivisions == divisions && result.audit.valid &&
           result.quality.valid && result.hex->sourceFaceTag >= 0 && result.hex->targetFaceTag >= 0,
           "linear HEX receipt");
    const auto expected = static_cast<Index>(divisions[0]) * divisions[1] * divisions[2];
    expect(output.countCells(mesh::CellType::Hex8) == expected &&
               output.countCells(mesh::CellType::Tet4) == 0, "exact linear volume divisions");
    options.hex->sourceFaceTag = result.hex->targetFaceTag;
    options.hex->targetFaceTag = result.hex->sourceFaceTag;
    options.hex->quadratic = true;
    const auto quadratic = geo::meshNativeCad(*cad.model, options, output);
    expect(quadratic.published, geo::nativeCadMeshReasonName(quadratic.reason));
    expect(quadratic.hex && quadratic.hex->elevation && quadratic.hex->elevation->published &&
           quadratic.hex->sourceFaceTag == options.hex->sourceFaceTag &&
           quadratic.hex->targetFaceTag == options.hex->targetFaceTag &&
           quadratic.hex->elevation->certifiedCells == static_cast<std::uint64_t>(expected) &&
           output.countCells(mesh::CellType::Hex27) == expected, "reversed quadratic sweep");
    for (Index i = 0; i < output.cellCount(); ++i) {
        const auto& classification = output.cell(i).onEntity;
        if (output.cell(i).type == mesh::CellType::Quad9)
            expect(classification.dim == 2 && cad.model->face(classification.tag), "original face tag");
        if (output.cell(i).type == mesh::CellType::Hex27)
            expect(classification.dim == 3 && cad.model->solid(classification.tag), "original body tag");
    }
    if (method == geo::CadHexMethod::Swept) {
        const auto straightHash = mesh::meshHash(output);
        options.hex->curved = true;
        const auto curved = geo::meshNativeCad(*cad.model, options, output);
        expect(curved.published, geo::nativeCadMeshReasonName(curved.reason));
        expect(curved.hex && curved.hex->curved && curved.hex->elevation &&
               curved.hex->elevation->certifiedCells == static_cast<std::uint64_t>(expected) &&
               curved.hex->elevation->volume > 0 &&
               curved.hex->elevation->maximumCadErrorEstimate > 0 &&
               curved.hex->elevation->maximumCadSampleError <= curved.hex->elevation->maximumCadErrorEstimate &&
               curved.bodies.at(0).relativeVolumeError < quadratic.bodies.at(0).relativeVolumeError &&
               mesh::meshHash(output) != straightHash, "curved annulus geometry and volume qualification");
    }
    const auto hash = mesh::meshHash(output);
    options.hex->targetFaceTag = 99999999;
    expect(!geo::meshNativeCad(*cad.model, options, output).published &&
           mesh::meshHash(output) == hash, "unsupported cap request changed destination");
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    try {
        qualify(argv[1], geo::CadHexMethod::Mapped, {3, 2, 4}, {1.3, 1.1, 1.5});
        qualify(argv[2], geo::CadHexMethod::Swept, {2, 65, 4}, {1.25, 1, 1.4});
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << failure.what() << '\n';
        return 1;
    }
}
