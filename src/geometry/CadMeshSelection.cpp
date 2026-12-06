// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#include "paacs/geometry/CadMeshSelection.hpp"

#include "paacs/geometry/CadBoundaryExport.hpp"
#include "paacs/geometry/ExperimentalCadVolume.hpp"
#include "paacs/geometry/OcctTet10Mesher.hpp"

#include <algorithm>
#include <array>
#include <new>
#include <span>
#include <stdexcept>

namespace paacs::geo {
namespace {

constexpr std::array dimensionNames{"volume", "surface", "curve"};
constexpr std::array familyNames{"auto", "tet", "hex", "mixed", "tri", "line", "quad"};
constexpr std::array methodNames{"auto", "unstructured", "mapped", "swept", "hex-dominant", "wall-layers"};
constexpr std::array geometryNames{"auto", "straight", "curved"};

template<class Enum, std::size_t N>
Enum parse(const std::array<const char*, N>& names, std::string_view name, const char* error) {
    const auto found = std::find(names.begin(), names.end(), name);
    if (found == names.end()) throw std::invalid_argument(error);
    return static_cast<Enum>(found - names.begin());
}

bool hasSpatialControls(const NativeCadMeshOptions& options) noexcept {
    return options.useSpatialSizing || options.minimumSize != 0 ||
        !options.faceSizes.empty() || !options.sizeBoxes.empty() ||
        options.geometry.spatialField || !options.geometry.bodyControls.empty();
}

NativeCadMeshReason layerReason(OcctPrismLayerReason reason) noexcept {
    switch (reason) {
        case OcctPrismLayerReason::None: return NativeCadMeshReason::None;
        case OcctPrismLayerReason::InvalidRequest: return NativeCadMeshReason::InvalidRequest;
        case OcctPrismLayerReason::UnsupportedBody: return NativeCadMeshReason::UnsupportedBody;
        case OcctPrismLayerReason::UnsupportedWallFace: return NativeCadMeshReason::UnsupportedControl;
        case OcctPrismLayerReason::BudgetExceeded: return NativeCadMeshReason::BudgetExceeded;
        case OcctPrismLayerReason::Cancelled: return NativeCadMeshReason::Cancelled;
        case OcctPrismLayerReason::AllocationFailed: return NativeCadMeshReason::AllocationFailed;
        case OcctPrismLayerReason::CoreMeshingFailed: return NativeCadMeshReason::MeshingFailed;
        case OcctPrismLayerReason::LayersConsumeCore:
        case OcctPrismLayerReason::InvalidLayerGeometry:
        case OcctPrismLayerReason::BoundaryAuditFailed:
        case OcctPrismLayerReason::GeometryTolerance: return NativeCadMeshReason::GeometryError;
        case OcctPrismLayerReason::InternalError: return NativeCadMeshReason::InternalError;
    }
    return NativeCadMeshReason::InternalError;
}

NativeCadMeshReason edgeReason(CadBoundaryEdgeReason reason) noexcept {
    switch (reason) {
        case CadBoundaryEdgeReason::None: return NativeCadMeshReason::None;
        case CadBoundaryEdgeReason::InvalidRequest: return NativeCadMeshReason::InvalidRequest;
        case CadBoundaryEdgeReason::BudgetExceeded: return NativeCadMeshReason::BudgetExceeded;
        case CadBoundaryEdgeReason::Cancelled: return NativeCadMeshReason::Cancelled;
        case CadBoundaryEdgeReason::AllocationFailed: return NativeCadMeshReason::AllocationFailed;
        case CadBoundaryEdgeReason::InternalError: return NativeCadMeshReason::InternalError;
        default: return NativeCadMeshReason::GeometryError;
    }
}

} // namespace

bool CadMeshSelection::isDefault() const noexcept {
    return dimension == CadMeshDimension::Volume && family == CadMeshFamily::Auto &&
           method == CadMeshMethod::Auto && order == 1 && geometry == CadMeshGeometry::Auto;
}

CadMeshSelection parseCadMeshSelection(std::string_view dimension, std::string_view family,
                                       std::string_view method, unsigned order,
                                       std::string_view geometry) {
    if (order != 1 && order != 2) throw std::invalid_argument("mesh order must be 1 or 2");
    return {
        parse<CadMeshDimension>(dimensionNames, dimension, "mesh dimension must be volume, surface or curve"),
        parse<CadMeshFamily>(familyNames, family, "mesh family must be auto, tet, hex, mixed, tri, quad or line"),
        parse<CadMeshMethod>(methodNames, method, "unknown CAD meshing method"),
        order,
        parse<CadMeshGeometry>(geometryNames, geometry, "mesh geometry must be auto, straight or curved")
    };
}

const char* cadMeshDimensionName(CadMeshDimension value) noexcept {
    return dimensionNames[static_cast<std::size_t>(value)];
}
const char* cadMeshFamilyName(CadMeshFamily value) noexcept {
    return familyNames[static_cast<std::size_t>(value)];
}
const char* cadMeshMethodName(CadMeshMethod value) noexcept {
    return methodNames[static_cast<std::size_t>(value)];
}
const char* cadMeshGeometryName(CadMeshGeometry value) noexcept {
    return geometryNames[static_cast<std::size_t>(value)];
}

NativeCadMeshOutcome meshCadSelection(const OcctModel& model, const NativeCadMeshOptions& input,
    const CadMeshSelection& choice, const OcctPrismLayerOptions& layerControl,
    mesh::Mesh& destination, CadMeshSelectionReport& report) noexcept {
    report = {};
    NativeCadMeshOutcome outcome;
    outcome.assemblyPolicy = input.assemblyPolicy;
    const auto reject = [&](NativeCadMeshReason reason, const char* diagnostic) {
        outcome.reason = reason;
        outcome.published = false;
        outcome.destinationUnchanged = true;
        report.diagnostic = diagnostic;
    };
    const auto unsupported = [&](const char* diagnostic) {
        reject(NativeCadMeshReason::UnsupportedControl, diagnostic);
    };
    try {
        if ((choice.order != 1 && choice.order != 2) ||
            (choice.order == 1 && choice.geometry != CadMeshGeometry::Auto)) {
            unsupported("geometry_mapping_requires_quadratic_order");
            return outcome;
        }
        if (choice.method != CadMeshMethod::WallLayers &&
            (!layerControl.wallFaceTags.empty() || layerControl.fitLayersToGap || layerControl.minimumCoreThickness != 0)) {
            unsupported("wall_controls_require_wall_layers_method");
            return outcome;
        }
        if (choice.isDefault() && !input.hex) {
            return meshNativeCad(model, input, destination);
        }

        auto options = input;
        if ((choice.method == CadMeshMethod::Mapped || choice.method == CadMeshMethod::Swept) &&
            !options.hex) {
            options.hex.emplace();
        }
        mesh::Mesh candidate;
        const bool quadPreview = choice.dimension == CadMeshDimension::Surface &&
            (choice.family == CadMeshFamily::Quad || (choice.family == CadMeshFamily::Auto &&
                (choice.method == CadMeshMethod::Mapped || choice.method == CadMeshMethod::Swept)));
        if (choice.dimension != CadMeshDimension::Volume && !quadPreview) {
            const auto family = choice.dimension == CadMeshDimension::Surface
                ? CadMeshFamily::Tri : CadMeshFamily::Line;
            if ((choice.family != CadMeshFamily::Auto && choice.family != family) ||
                (choice.method != CadMeshMethod::Auto && choice.method != CadMeshMethod::Unstructured) ||
                choice.order != 1 || options.hex || hasSpatialControls(options) ||
                options.geometry.minimumElementQuality || options.geometry.warningElementQuality) {
                unsupported("standalone_boundary_requires_uniform_linear_mesh");
                return outcome;
            }
            options.elements = algo::PrimitiveElements::Tet4;
            options.assemblyPolicy = NativeCadAssemblyPolicy::ConformingDomain;
            ExperimentalCadBoundary boundary;
            auto prepared = prepareExperimentalCadBoundary(model, options, boundary);
            outcome.validationWork = prepared.work;
            outcome.totalSeconds = prepared.seconds;
            if (!prepared.prepared) {
                reject(prepared.reason, prepared.diagnostic);
                return outcome;
            }
            report.boundaryTriangles = prepared.triangles;
            if (choice.dimension == CadMeshDimension::Surface) {
                candidate.swap(boundary.boundary);
            } else {
                const auto work = std::min(options.maximumValidationWork, options.geometry.maximumMeshingWork);
                if (prepared.work >= work) {
                    reject(NativeCadMeshReason::BudgetExceeded, "cad_edge_export_work");
                    return outcome;
                }
                CadBoundaryEdgeOptions edgeOptions;
                edgeOptions.maximumNodes = options.geometry.maximumNodes;
                edgeOptions.maximumTriangles = options.geometry.maximumCells;
                edgeOptions.maximumSegments = options.geometry.maximumCells;
                edgeOptions.maximumWork = work - prepared.work;
                edgeOptions.maximumWorkingBytes = options.maximumPrimitiveWorkingBytes;
                edgeOptions.maximumOutputBytes = options.geometry.maximumOutputBytes;
                edgeOptions.maximumChordError = boundary.maximumChordError;
                edgeOptions.maximumNodeError = std::max(edgeOptions.maximumNodeError, prepared.maximumNodeError);
                edgeOptions.cancellation = options.geometry.cancellation;
                auto edges = exportCadBoundaryEdges(model, boundary.solidTag, boundary.boundary,
                                                     edgeOptions, candidate);
                outcome.validationWork += edges.work;
                outcome.totalSeconds += edges.seconds;
                if (!edges.complete) {
                    reject(edgeReason(edges.reason), cadBoundaryEdgeReasonName(edges.reason));
                    return outcome;
                }
                report.cadEdgeSegments = edges.segments;
            }
        } else if (choice.method == CadMeshMethod::WallLayers) {
            if ((choice.family != CadMeshFamily::Auto && choice.family != CadMeshFamily::Mixed) ||
                choice.order != 1 || layerControl.wallFaceTags.empty() || options.hex ||
                hasSpatialControls(options) || options.useAdvancingInteriorFront.has_value() ||
                options.allowNativeSourceFallback || options.recoverBoundaryBeforeInteriorSites ||
                options.useTrimmedRayWitnesses || options.useThinRegionOrdering ||
                options.curvaturePointsPerTurn) {
                unsupported("wall_layers_require_explicit_walls_and_uniform_linear_mixed_mesh");
                return outcome;
            }
            auto layers = layerControl;
            layers.targetSize = options.geometry.targetSize;
            layers.maximumChordError = options.maximumChordError;
            layers.maximumRelativeVolumeError = options.maximumRelativeVolumeError;
            layers.maximumNodes = options.geometry.maximumNodes;
            layers.maximumCells = options.geometry.maximumCells;
            layers.maximumOutputBytes = options.geometry.maximumOutputBytes;
            layers.maximumWorkingBytes = options.maximumPrimitiveWorkingBytes;
            layers.maximumWork = options.geometry.maximumMeshingWork;
            layers.maximumValidationWork = options.maximumValidationWork;
            layers.threads = options.geometry.threads;
            layers.cancellation = options.geometry.cancellation;
            layers.auditLimits.maximumFaceUses = options.geometry.maximumAuditFaceUses;
            layers.auditLimits.maximumTemporaryBytes = options.geometry.maximumAuditTemporaryBytes;
            report.layers = meshOcctPrismLayers(model, layers, candidate);
            const auto& built = *report.layers;
            outcome.audit = built.audit;
            outcome.quality = built.quality;
            if (!built.published) {
                reject(layerReason(built.reason), occtPrismLayerReasonName(built.reason));
                return outcome;
            }
            if (outcome.quality.minimumQuality < options.geometry.minimumElementQuality) {
                reject(NativeCadMeshReason::QualityRequirementNotMet, "minimum_mixed_cell_quality");
                return outcome;
            }
            outcome.qualityWarning = outcome.quality.minimumQuality < options.geometry.warningElementQuality;
            outcome.validatedParts = 1;
        } else if (quadPreview || choice.family == CadMeshFamily::Hex || choice.method == CadMeshMethod::HexDominant ||
                   choice.method == CadMeshMethod::Mapped || choice.method == CadMeshMethod::Swept) {
            const bool mixed = choice.method == CadMeshMethod::HexDominant;
            if ((mixed && choice.family != CadMeshFamily::Auto && choice.family != CadMeshFamily::Mixed) ||
                (!mixed && !quadPreview && choice.family != CadMeshFamily::Auto && choice.family != CadMeshFamily::Hex) ||
                (quadPreview && choice.method != CadMeshMethod::Mapped && choice.method != CadMeshMethod::Swept) ||
                (choice.method == CadMeshMethod::Unstructured) ||
                (choice.method == CadMeshMethod::Auto && options.hex) ||
                (choice.order == 2 && (!options.hex || mixed)) ||
                (choice.geometry == CadMeshGeometry::Curved && choice.method != CadMeshMethod::Swept)) {
                unsupported("unsupported_hex_method_family_or_order");
                return outcome;
            }
            if (hasSpatialControls(options)) {
                unsupported("explicit_hex_selection_requires_uniform_sizing");
                return outcome;
            }
            options.elements = algo::PrimitiveElements::HexDominant;
            if (model.solids().size() == 1)
                options.assemblyPolicy = NativeCadAssemblyPolicy::ConformingDomain;
            if (options.hex) {
                options.hex->method = choice.method == CadMeshMethod::Mapped
                    ? CadHexMethod::Mapped : CadHexMethod::Swept;
                options.hex->quadratic = choice.order == 2;
                options.hex->curved = choice.geometry == CadMeshGeometry::Curved;
            }
            outcome = meshNativeCad(model, options, candidate);
            if (!outcome.published) {
                report.diagnostic = nativeCadMeshReasonName(outcome.reason);
                return outcome;
            }
            std::uint64_t hexes = 0, volumes = 0;
            const auto expected = choice.order == 1 ? mesh::CellType::Hex8 : mesh::CellType::Hex27;
            for (Index i = 0; i < candidate.cellCount(); ++i) {
                const auto& cell = candidate.cell(i);
                if (cell.onEntity.dim != 3) continue;
                ++volumes;
                if (cell.type == expected) ++hexes;
            }
            if (hexes == 0 || (!mixed && hexes != volumes)) {
                unsupported("requested_hex_family_unavailable_on_geometry");
                return outcome;
            }
            if (quadPreview) {
                if (!outcome.hex || outcome.hex->sourceFaceTag <= 0) {
                    unsupported("quad_preview_requires_a_known_source_face");
                    return outcome;
                }
                const auto boundaryType = choice.order == 1 ? mesh::CellType::Quad4 : mesh::CellType::Quad9;
                const auto count = static_cast<std::size_t>(mesh::nodesPerCell(boundaryType));
                if (static_cast<std::uint64_t>(candidate.nodeCount()) >
                    options.maximumPrimitiveWorkingBytes / sizeof(Index)) {
                    reject(NativeCadMeshReason::BudgetExceeded, "quad_preview_node_remap");
                    return outcome;
                }
                std::vector<Index> compact(static_cast<std::size_t>(candidate.nodeCount()), kInvalidIndex);
                mesh::Mesh face;
                for (Index i = 0; i < candidate.cellCount(); ++i) {
                    const auto& cell = candidate.cell(i);
                    if (cell.type != boundaryType || cell.onEntity.dim != 2 ||
                        cell.onEntity.tag != outcome.hex->sourceFaceTag) continue;
                    std::array<Index, 9> ids{};
                    const auto* source = candidate.cellNodes(i);
                    for (std::size_t k = 0; k < count; ++k) {
                        auto& mapped = compact[static_cast<std::size_t>(source[k])];
                        if (mapped == kInvalidIndex)
                            mapped = face.addNode(candidate.node(source[k]), candidate.nodeClass(source[k]));
                        ids[k] = mapped;
                    }
                    face.addCell(boundaryType, std::span<const Index>(ids.data(), count), cell.onEntity);
                }
                if (!face.cellCount()) {
                    reject(NativeCadMeshReason::GeometryError, "quad_preview_has_no_source_cells");
                    return outcome;
                }
                candidate.swap(face);
                outcome.audit = {};
                outcome.quality = {};
                outcome.validatedParts = 0;
            }
        } else {
            if ((choice.family != CadMeshFamily::Auto && choice.family != CadMeshFamily::Tet) ||
                (choice.method != CadMeshMethod::Auto && choice.method != CadMeshMethod::Unstructured) ||
                options.hex) {
                unsupported("invalid_tetrahedral_method_or_family");
                return outcome;
            }
            options.elements = algo::PrimitiveElements::Tet4;
            if (choice.method == CadMeshMethod::Unstructured) {
                if (options.useAdvancingInteriorFront == false) {
                    unsupported("unstructured_method_requires_native_interior_placement");
                    return outcome;
                }
                options.useAdvancingInteriorFront = true;
            }
            auto result = choice.order == 1
                ? meshNativeCad(model, options, destination)
                : meshNativeCadTet10(model, options, choice.geometry == CadMeshGeometry::Straight
                    ? NativeCadTet10Geometry::Straight : NativeCadTet10Geometry::Curved, destination);
            report.diagnostic = result.published || !result.tet10
                ? nativeCadMeshReasonName(result.reason) : result.tet10->diagnostic;
            return result;
        }
        if (options.geometry.cancellation && options.geometry.cancellation->load(std::memory_order_relaxed)) {
            reject(NativeCadMeshReason::Cancelled, "cancelled_before_publication");
            return outcome;
        }
        destination.swap(candidate);
        outcome.published = true;
        outcome.destinationUnchanged = false;
        outcome.reason = NativeCadMeshReason::None;
        report.diagnostic = "none";
    } catch (const std::bad_alloc&) {
        reject(NativeCadMeshReason::AllocationFailed, "allocation_failed");
    } catch (...) {
        reject(NativeCadMeshReason::InternalError, "cad_mesh_selection_internal_error");
    }
    return outcome;
}
} // namespace paacs::geo
