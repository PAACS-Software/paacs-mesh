// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "paacs/geometry/OcctMesher.hpp"
#include "paacs/geometry/OcctPrismLayerMesher.hpp"
#include <string_view>

namespace paacs::geo {

enum class CadMeshDimension { Volume, Surface, Curve };
enum class CadMeshFamily { Auto, Tet, Hex, Mixed, Tri, Line, Quad };
enum class CadMeshMethod { Auto, Unstructured, Mapped, Swept, HexDominant, WallLayers };
enum class CadMeshGeometry { Auto, Straight, Curved };

struct CadMeshSelection {
    CadMeshDimension dimension = CadMeshDimension::Volume;
    CadMeshFamily family = CadMeshFamily::Auto;
    CadMeshMethod method = CadMeshMethod::Auto;
    unsigned order = 1;
    CadMeshGeometry geometry = CadMeshGeometry::Auto;

    [[nodiscard]] bool isDefault() const noexcept;
};

struct CadMeshSelectionReport {
    const char* diagnostic = "not_attempted";
    std::optional<OcctPrismLayerOutcome> layers;
    std::uint64_t boundaryTriangles = 0, cadEdgeSegments = 0;
};

CadMeshSelection parseCadMeshSelection(std::string_view dimension, std::string_view family,
                                       std::string_view method, unsigned order,
                                       std::string_view geometry);
const char* cadMeshDimensionName(CadMeshDimension) noexcept;
const char* cadMeshFamilyName(CadMeshFamily) noexcept;
const char* cadMeshMethodName(CadMeshMethod) noexcept;
const char* cadMeshGeometryName(CadMeshGeometry) noexcept;

// The ordinary native options remain authoritative for budgets, size and CAD
// tolerances. The layer options supply only wall tags and the layer schedule.
// An explicit family is strict. Failure preserves the previous destination.
NativeCadMeshOutcome meshCadSelection(const OcctModel&, const NativeCadMeshOptions&,
    const CadMeshSelection&, const OcctPrismLayerOptions&,
    mesh::Mesh& destination, CadMeshSelectionReport&) noexcept;

} // namespace paacs::geo
