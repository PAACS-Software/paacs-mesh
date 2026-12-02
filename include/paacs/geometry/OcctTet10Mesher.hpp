// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/geometry/OcctMesher.hpp"

namespace paacs::geo {

// Elevate a validated single-body native Tet4 mesh and retain its CAD tags and
// corner identities. The options describe that Tet4 source, including sizing
// and resource limits. Curved requests place the shared boundary midsides on
// the owning trimmed surface or original curve. In both modes each Tet10
// receives a whole-element Jacobian certificate before atomic publication.
// The CAD surface-distance measurements cover fixed sample locations.
NativeCadMeshOutcome meshNativeCadTet10(const OcctModel&, const NativeCadMeshOptions&,
                                        NativeCadTet10Geometry, mesh::Mesh&) noexcept;

} // namespace paacs::geo
