// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/geometry/OcctMesher.hpp"

#include <map>

namespace paacs::geo::detail {

struct WholeBodyPrimitive {
    algo::PrimitiveShape shape;
    std::map<int, int> faceTags;
    std::uint64_t recognitionWork = 0;
};

// Shares the analytic shape/common-volume proof of native mesh dispatch.
NativeCadMeshReason recognizeWholeBodyPrimitive(const OcctModel&, int bodyTag,
    const NativeCadMeshOptions&, WholeBodyPrimitive&) noexcept;

// Check generated faces against the original CAD and restore source IDs.
NativeCadMeshReason bindWholeBodyPrimitive(const OcctModel&, int bodyTag,
    const NativeCadMeshOptions&, double chordError, const WholeBodyPrimitive&,
    const mesh::Mesh& source, mesh::Mesh& destination) noexcept;

} // namespace paacs::geo::detail
