// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0
#pragma once

#include <atomic>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <Windows.h>
#endif

namespace paacs::io::detail {

inline std::atomic<std::uint64_t> meshOutputSequence{0};

template<class Serialize>
void writeAtomicMeshFile(const std::filesystem::path& path, const std::string& format,
                         Serialize serialize) {
    if (path.empty()) throw std::runtime_error("empty " + format + " output path");
    const auto destination = std::filesystem::absolute(path);
    struct Temporary {
        std::filesystem::path path;
        bool owned = false;
        ~Temporary() {
            if (owned) {
                std::error_code error;
                std::filesystem::remove(path, error);
            }
        }
    } temporary;
    std::ofstream stream;
    const auto tick = std::chrono::steady_clock::now().time_since_epoch().count();
    for (unsigned attempt = 0; attempt < 32; ++attempt) {
        temporary.path = destination;
        temporary.path += ".paacs-tmp-" + std::to_string(tick) + "-" +
            std::to_string(meshOutputSequence.fetch_add(1, std::memory_order_relaxed));
        try {
            stream.open(temporary.path, std::ios::out | std::ios::binary | std::ios::noreplace);
        } catch (...) {
            temporary.owned = stream.is_open();
            throw;
        }
        temporary.owned = stream.is_open();
        if (temporary.owned) break;
        std::error_code error;
        if (!std::filesystem::exists(temporary.path, error) || error)
            throw std::runtime_error("cannot create " + format + " output file");
        stream.clear();
    }
    if (!temporary.owned) throw std::runtime_error("cannot create unique " + format + " output file");
    serialize(stream);
    stream.close();
    if (!stream) throw std::runtime_error("cannot finish writing " + format + " output file");
#if defined(_WIN32)
    if (!MoveFileExW(temporary.path.c_str(), destination.c_str(), MOVEFILE_REPLACE_EXISTING))
        throw std::runtime_error("cannot publish " + format + " output file");
#else
    std::error_code error;
    std::filesystem::rename(temporary.path, destination, error);
    if (error) throw std::runtime_error("cannot publish " + format + " output file");
#endif
    temporary.owned = false;
}
} // namespace paacs::io::detail
