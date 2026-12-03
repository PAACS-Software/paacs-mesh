// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/mesh/Mesh.hpp"

#include <filesystem>

namespace paacs::io {

// Write a classified 3D mesh as Netgen ASCII VOL, without attached CAD.
// Dense domain and boundary IDs follow ascending original tags. Coordinates
// retain the mesh's units. Exterior faces and inter-material interfaces need
// explicit classifications and conforming, consistently oriented incidence.
// Invalid or unsupported input throws without replacing the destination.
void writeVolFile(const mesh::Mesh&, const std::filesystem::path&);

} // namespace paacs::io
