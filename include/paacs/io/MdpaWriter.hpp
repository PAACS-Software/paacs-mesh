// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/mesh/Mesh.hpp"

#include <filesystem>
#include <map>
#include <string>

namespace paacs::io {

struct MdpaOptions {
    // Optional registered Kratos names for the supplied cell types. Volume
    // cells use elementTypes, and curve and surface cells use conditionTypes.
    // Overrides use the same geometry and node order as the default type.
    std::map<mesh::CellType, std::string> elementTypes;
    std::map<mesh::CellType, std::string> conditionTypes;
};

// Write Kratos MDPA with one empty properties block. Coordinates retain their
// original units. Positive cell tags form CAD_BODY, CAD_FACE and CAD_EDGE
// submodel parts. Body parts include conditions with exact matching mesh faces.
// Invalid input or an I/O failure leaves any prior destination intact.
void writeMdpaFile(const mesh::Mesh&, const std::filesystem::path&, const MdpaOptions& = {});

} // namespace paacs::io
