// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once
// Private optional-adapter support for separate, coarse native box meshes.
// This does not weld body nodes or approve a general bonded interface.
#include "paacs/geometry/OcctMesher.hpp"
#include "paacs/algo/MixedMeshQuality.hpp"
#include "paacs/algo/StructuredBlock.hpp"
#include "paacs/mesh/LinearVolumeAudit.hpp"
#include <atomic>
#include <memory>

namespace paacs::geo::detail {
enum class OcctBoxContactReason : std::uint8_t {
    None, InvalidRequest, UnsupportedBody, PartialFaceContact, MaterialOverlap,
    NativeBooleanFailed, GeometryError, UnsupportedResolution, InvalidMesh,
    BudgetExceeded, Cancelled, AllocationFailed, SourceChanged, InternalError
};
// Optional per-meshing-call cache. Use on the calling thread only. Cached
// certificates apply only to the same imported model and exact source bytes.
class OcctBoxCertificateSession {
public:
    OcctBoxCertificateSession() noexcept;
    ~OcctBoxCertificateSession();
    OcctBoxCertificateSession(const OcctBoxCertificateSession&) = delete;
    OcctBoxCertificateSession& operator=(const OcctBoxCertificateSession&) = delete;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
    friend struct OcctBoxCertificateAccess;
};
// All accepted boxes use one right-handed frame. In the identity frame
// coordinates and comparisons retain their original exact world values.
struct OcctBoxFrame {
    Vec3 origin{};
    std::array<Vec3, 3> axes{Vec3{1,0,0}, Vec3{0,1,0}, Vec3{0,0,1}};
    bool identity = true;
    double roundoff = 0;
    std::array<double, 3> containmentRoundoff{}; // bounded by distinct face-plane spacing
    Vec3 toLocal(Vec3 world) const noexcept {
        if (identity) return world;
        const auto delta = world - origin;
        return {delta.dot(axes[0]), delta.dot(axes[1]), delta.dot(axes[2])};
    }
    Vec3 toWorld(Vec3 local) const noexcept {
        if (identity) return local;
        return origin + axes[0] * local.x + axes[1] * local.y + axes[2] * local.z;
    }
};
struct OcctBoxAssemblyFrame {
    // Projected native corner interval and the common plane it supports.
    struct Plane { double lower, upper, coordinate; };
    OcctBoxFrame frame;
    std::array<std::vector<Plane>, 3> planes;
};
struct OcctBoxContactOptions {
    std::uint64_t maximumWork = 2'000'000;
    std::uint64_t maximumSnapshotBytes = 64ULL * 1024 * 1024;
    std::uint64_t maximumWorkingBytes = 512ULL * 1024 * 1024;
    const std::atomic<bool>* cancellation = nullptr;
    OcctBoxCertificateSession* certificateSession = nullptr;
    bool allowPartialFace = false;
    bool requireGridSources = false; // include full faces in a multi-body imprint
    const OcctBoxAssemblyFrame* assemblyFrame = nullptr;
};
struct OcctBoxAssemblyFrameOutcome {
    OcctBoxAssemblyFrame assembly;
    OcctBoxContactReason reason = OcctBoxContactReason::InternalError;
    std::uint64_t workUsed = 0;
};
OcctBoxAssemblyFrameOutcome prepareOcctBoxAssemblyFrame(const OcctModel&, const OcctBoxContactOptions&) noexcept;
// Exact intersection of the contacting rectangles. Both arrays follow the
// body argument order. An overhang can leave part of each original face exposed.
struct OcctBoxFootprint {
    Vec3 lower{}, upper{};
    int normalAxis = -1;
    std::array<bool, 2> wholeFaces{true, true};
    bool needsImprint() const noexcept { return !wholeFaces[0] || !wholeFaces[1]; }
    std::array<int, 2> faceTags{-1, -1};
    double area = 0;
    OcctBoxFrame frame;
};
struct OcctBoxGridSource {
    Vec3 lower{}, upper{};
    algo::StructuredBlockGeometry block;
    OcctBoxFrame frame;
};
struct OcctBoxFaceContactOutcome {
    bool admitted = false, sourceImmutabilityVerified = false;
    OcctBoxContactReason reason = OcctBoxContactReason::InternalError;
    int firstBodyTag = -1, secondBodyTag = -1;
    std::uint64_t workUsed = 0;
    double nativeSkinArea = 0, expectedFullFaceArea = 0;
    OcctBoxFootprint footprint;
    std::optional<NativeCadBoxInterface> measurements;
    std::array<OcctBoxGridSource, 2> gridSources; // populated for partial joins or when requested
};
// Certifies both actual native solids as boxes in the selected common frame
// with eight distinct corners and complete native expected-box Common volume. Material overlap,
// edge and point contacts are refused. Partial rectangular contacts
// require allowPartialFace. Native operations use deep
// copies. The caller must still pair every contact triangle exactly, uniquely
// and with opposite winding, and compare its summed area with nativeSkinArea.
OcctBoxFaceContactOutcome admitOcctBoxFaceContact(const OcctModel&, int firstBodyTag,
    int secondBodyTag, const OcctBoxContactOptions& = {}) noexcept;

struct OcctBoxCornerEvaluationOutcome {
    bool published = false, destinationUnchanged = true;
    bool sourceImmutabilityVerified = false;
    OcctBoxContactReason reason = OcctBoxContactReason::InternalError;
    std::uint64_t workUsed = 0, evaluatedVertices = 0, nativeInclusionSamples = 0;
    double maximumEndpointCorrection = 0;
    double maximumBoundaryNodeError = 0, maximumBoundarySampleError = 0;
    double cadVolume = 0, meshVolume = 0;
    mesh::LinearVolumeAudit audit;
    algo::MixedMeshQualityReport quality;
};
// Only an eight-node, six-Tet4/twelve-Tri3 body is supported. Each distinct node
// must already carry a unique owned original CAD vertex tag. Coordinates are
// evaluated from that identity, never inferred by proximity. Counts, cell
// connectivity and all node/cell classifications are preserved. Exact positive
// Tet signs, native node/centroid inclusion, original face coverage/projection,
// incidence, volume and quality are checked before one transactional swap.
// Call only for bodies belonging to an admitted full-face contact; the caller
// retains whole-output/contact/audit/quality/cancellation publication gates.
// Work counts explicit PAACS visits/native calls; cancellation is cooperative.
// Logical snapshot/working bounds exclude OCCT allocation and process RSS.
OcctBoxCornerEvaluationOutcome evaluateOcctBoxContactCorners(const OcctModel&,
    int bodyTag, const OcctBoxContactOptions&, mesh::Mesh& body) noexcept;
const char* occtBoxContactReasonName(OcctBoxContactReason) noexcept;
} // namespace paacs::geo::detail
