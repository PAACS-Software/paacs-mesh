// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "OcctModelInternal.hpp"
#include "paacs/geometry/OcctBoundary.hpp"
#include "paacs/geometry/OcctMesher.hpp"
#include "paacs/sizing/RegionSizeField.hpp"
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace paacs::geo::detail {

class OcctSpatialSizing {
public:
    OcctSpatialSizing(const OcctModel& model, const NativeCadMeshOptions& options,
                      sizing::RegionSizeField boxes)
        : model_(model), boxes_(std::move(boxes)), global_(options.geometry.targetSize) {
        faces_.reserve(options.faceSizes.size());
        for (const auto& control : options.faceSizes) {
            Bnd_Box bounds;
            BRepBndLib::AddOptimal(OcctModelAccess::face(model, control.faceTag), bounds, false, true);
            Vec3 lower{}, upper{};
            bounds.Get(lower.x, lower.y, lower.z, upper.x, upper.y, upper.z);
            auto effective = control;
            effective.size = std::max(control.size, options.minimumSize);
            faces_.push_back({effective, lower, upper});
        }
    }

    std::uint64_t queryWork() const { return boxes_.boxQueryWorkBound() + faces_.size(); }
    const sizing::RegionSizeField& boxes() const { return boxes_; }

    double eval(Vec3 point, int onFace = -1) const {
        auto h = boxes_.eval(point);
        for (const auto& face : faces_) {
            if (face.control.size >= h) continue;
            if (face.control.faceTag == onFace || (face.control.growth == 1 && face.control.transitionDistance == 0)) {
                h = face.control.size;
                continue;
            }
            const auto separation = [](double p, double lo, double hi) {
                return std::max({0., lo - p, p - hi});
            };
            const auto lowerBound = std::hypot(separation(point.x, face.lower.x, face.upper.x),
                separation(point.y, face.lower.y, face.upper.y),
                separation(point.z, face.lower.z, face.upper.z));
            if (face.control.targetAtDistance(lowerBound, global_) >= h) continue;
            Vec3 closest;
            if (!closestPointOnOcctFace(model_, face.control.faceTag, point, closest))
                throw std::runtime_error("native sizing could not project onto the selected trimmed face");
            h = std::min(h, face.control.targetAtDistance((point - closest).norm(), global_));
        }
        return h;
    }

    // Conservative minimum over a cell box. Analytic volume controls retain
    // their exact bound; trimmed-face distance uses its 1-Lipschitz property.
    // This exposes enclosed fine regions without depending on vertex samples.
    double minimumOnBox(Vec3 lower, Vec3 upper) const {
        auto h=boxes_.minimumOnBox(lower,upper);
        const auto center=lower+(upper-lower)*.5;
        const auto radius=(upper-lower).norm()*.5;
        for (const auto& face:faces_) {
            if (face.control.size>=h) continue;
            if (face.control.growth==1 && face.control.transitionDistance==0) {h=face.control.size;continue;}
            const auto gap=[](double a,double b,double c,double d) {
                return std::max({0.,a-d,c-b});
            };
            auto distance=std::hypot(gap(lower.x,upper.x,face.lower.x,face.upper.x),
                gap(lower.y,upper.y,face.lower.y,face.upper.y),
                gap(lower.z,upper.z,face.lower.z,face.upper.z));
            if (face.control.targetAtDistance(distance, global_)>=h) continue;
            Vec3 closest;
            if (!closestPointOnOcctFace(model_,face.control.faceTag,center,closest))
                throw std::runtime_error("native sizing could not bound the selected trimmed face");
            distance=std::max(distance,std::max(0.,(center-closest).norm()-radius));
            h=std::min(h,face.control.targetAtDistance(distance, global_));
        }
        return h;
    }

private:
    struct Face {
        CadFaceSizeControl control;
        Vec3 lower, upper;
    };
    const OcctModel& model_;
    sizing::RegionSizeField boxes_;
    double global_;
    std::vector<Face> faces_;
};
}
