// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include "OcctBoxContact.hpp"

namespace paacs::geo::detail {
// Both cap loops run counterclockwise in the shared XY plane. Edge i spans
// corner i to corner (i+1)%4. Cap 0 is the lower end of the extrusion.
struct OcctPadRectangle {
    int bodyTag = -1;
    std::array<Vec2, 4> corners{};
    std::array<double, 2> z{};
    std::array<int, 2> capFaces{};
    std::array<int, 4> sideFaces{}, uprightEdges{};
    std::array<std::array<int, 4>, 2> vertices{}, capEdges{};
};

struct OcctPadContact {
    OcctBoxFaceContactOutcome contact;
    OcctBoxFrame frame;
    std::array<OcctPadRectangle, 2> bodies;
    std::vector<Vec2> overlap;
};

OcctPadContact admitOcctPadContact(const OcctModel& model, int firstBodyTag, int secondBodyTag,
                                   const OcctBoxContactOptions& options) noexcept;
} // namespace paacs::geo::detail
