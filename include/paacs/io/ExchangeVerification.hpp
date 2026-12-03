// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once

#include "paacs/mesh/Mesh.hpp"

#include <cstdint>
#include <filesystem>

namespace paacs::io {

enum class ExchangeFormat : std::uint8_t { Vtk, Msh };
enum class ExchangeVerificationReason : std::uint8_t {
    None, InvalidRequest, InvalidReference, IoError, Truncated,
    Malformed, MeshMismatch, ResourceLimit, AllocationFailed, InternalError
};

struct ExchangeVerificationLimits {
    std::uint64_t maximumBytes = 1ULL << 30;
    std::uint64_t maximumNodes = 5'000'000;
    std::uint64_t maximumCells = 5'000'000;
    std::uint64_t maximumTemporaryBytes = 256ULL << 20;
    bool volumeOnly = false;
};

struct ExchangeVerificationOutcome {
    bool completed = false;
    ExchangeVerificationReason reason = ExchangeVerificationReason::InternalError;
    std::uint64_t bytes = 0;
    std::uint64_t nodesChecked = 0, cellsChecked = 0;
    std::uint64_t nodeClassificationsChecked = 0, cellClassificationsChecked = 0;
    std::uint64_t defaultedNodeClassifications = 0, defaultedCellClassifications = 0;
    // Zero-based reference IDs. A section-level error uses kInvalidIndex.
    Index issueRecord = kInvalidIndex;
    const char* issueField = "none";
};

// Read PAACS's legacy VTK 3.0 unstructured-grid ASCII or MSH 4.1 ASCII
// export and compare it to the reference. This checks the exact emitted
// records and order. It does not import unrelated VTK/MSH dialects or
// certify geometry. VTK can verify a volume-only export while retaining all
// the original node records. MSH reports the writer's default classifications
// when the reference supplies no explicit dimension or tag.
// File bytes, reference counts and the MSH sort/index payload are bounded.
ExchangeVerificationOutcome verifyMeshExchange(
    const mesh::Mesh& reference, const std::filesystem::path& path, ExchangeFormat,
    const ExchangeVerificationLimits& = {}) noexcept;
// Detects .vtk or .msh case-insensitively.
ExchangeVerificationOutcome verifyMeshExchange(
    const mesh::Mesh& reference, const std::filesystem::path& path,
    const ExchangeVerificationLimits& = {}) noexcept;

const char* exchangeVerificationReasonName(ExchangeVerificationReason) noexcept;

} // namespace paacs::io
