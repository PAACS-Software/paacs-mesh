// PAACS Mesh
// Project author: Paul LeDewhurst
// Copyright PAACS Software Ltd.
// SPDX-License-Identifier: MPL-2.0

#pragma once
#include "paacs/io/ExchangeVerification.hpp"
#include "paacs/topo/ElementTraits.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <compare>
#include <fstream>
#include <limits>
#include <locale>
#include <new>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace paacs::io::detail {
using Reason = ExchangeVerificationReason;
struct Failure {
    Reason reason;
    const char* field;
    Index record = kInvalidIndex;
};

class Reader {
public:
    Reader(const std::filesystem::path& path, std::uint64_t limit)
        : limit_(limit) {
        if (!input_.open(path, std::ios::in | std::ios::binary))
            throw Failure{Reason::IoError, "file"};
    }

    void field(const char* name, Index record = kInvalidIndex) noexcept {
        field_ = name;
        record_ = record;
    }

    [[noreturn]] void fail(Reason reason) const {
        throw Failure{reason, field_, record_};
    }

    void line(std::string_view expected) {
        std::size_t used = 0;
        int character = peek();
        while (character != '\n') {
            if (character == eof) fail(Reason::Truncated);
            if (used == token_.size()) fail(Reason::Malformed);
            token_[used++] = static_cast<char>(take());
            character = peek();
        }
        take();
        if (used && token_[used - 1] == '\r') --used;
        if (std::string_view(token_.data(), used) != expected) fail(Reason::Malformed);
    }

    void skipEmptyLines() {
        while (recordSpace(peek())) take();
    }

    std::string identifier(std::size_t maxLength) {
        skipHorizontalSpace();
        std::string name;
        while (peek() != eof && !recordSpace(peek())) {
            if (name.size() >= maxLength) fail(Reason::ResourceLimit);
            if (peek() < 33 || peek() > 126) fail(Reason::Malformed);
            name.push_back(static_cast<char>(take()));
        }
        if (name.empty()) fail(Reason::Malformed);
        return name;
    }

    void expect(std::string_view expected) {
        if (token() != expected) fail(Reason::Malformed);
    }

    bool oneOf(std::string_view first, std::string_view second) {
        const auto actual = token();
        if (actual == first) return true;
        if (actual == second) return false;
        fail(Reason::Malformed);
    }

    void matchText(std::string_view expected) {
        if (token() != expected) fail(Reason::MeshMismatch);
    }

    void endRecord() {
        skipHorizontalSpace();
        if (peek() == eof) fail(Reason::Truncated);
        if (peek() != '\n') fail(Reason::Malformed);
        take();
    }

    template<class T>
    T number() {
        const auto word = token();
        T value{};
        const char* const end = word.data() + word.size();
        if constexpr (requires { std::from_chars(word.data(), end, value); }) {
            const auto parsed = std::from_chars(word.data(), end, value);
            if (parsed.ec != std::errc{} || parsed.ptr != end) fail(Reason::Malformed);
        } else {
            // Older libc++ has integral from_chars only.
            if (word.front() == '+' || word.find_first_of("xX") != std::string_view::npos)
                fail(Reason::Malformed);
            std::istringstream input{std::string(word)};
            input.imbue(std::locale::classic());
            input >> std::noskipws >> value;
            // Locale-backed stream extraction may set failbit for a valid
            // subnormal. The exact comparison below still checks its value.
            if (!input.eof() || (!input && std::fpclassify(value) != FP_SUBNORMAL))
                fail(Reason::Malformed);
            const auto significand = word.substr(0, word.find_first_of("eE"));
            if (value == T{} && significand.find_first_of("123456789") != std::string_view::npos)
                fail(Reason::Malformed);
        }
        return value;
    }

    template<class T>
    void match(T expected) {
        if (number<T>() != expected) fail(Reason::MeshMismatch);
    }

    void matchCoordinate(double expected) {
        const double actual = number<double>();
        if (!std::isfinite(actual)) fail(Reason::Malformed);
        if (std::bit_cast<std::uint64_t>(actual) != std::bit_cast<std::uint64_t>(expected))
            fail(Reason::MeshMismatch);
    }

    void finish() {
        field("end_of_file");
        while (recordSpace(peek())) take();
        if (peek() != eof) fail(Reason::Malformed);
    }

    std::uint64_t consumed() const noexcept { return consumed_; }

private:
    static constexpr int eof = std::char_traits<char>::eof();

    int peek() { return input_.sgetc(); }
    int take() {
        if (consumed_ >= limit_) fail(Reason::ResourceLimit);
        const int character = input_.sbumpc();
        if (character != eof) ++consumed_;
        return character;
    }
    static bool horizontalSpace(int character) noexcept {
        return character == ' ' || character == '\r' || character == '\t';
    }
    static bool recordSpace(int character) noexcept {
        return character == '\n' || horizontalSpace(character);
    }
    void skipHorizontalSpace() {
        while (horizontalSpace(peek())) take();
    }
    std::string_view token() {
        skipHorizontalSpace();
        std::size_t used = 0;
        int character = peek();
        if (character == eof) fail(Reason::Truncated);
        if (character == '\n') fail(Reason::Malformed);
        while (character != eof && !recordSpace(character)) {
            if (used == token_.size() || character < 33 || character > 126)
                fail(Reason::Malformed);
            token_[used++] = static_cast<char>(take());
            character = peek();
        }
        return {token_.data(), used};
    }

    std::filebuf input_;
    std::array<char, 96> token_{};
    std::uint64_t limit_, consumed_ = 0;
    const char* field_ = "file";
    Index record_ = kInvalidIndex;
};

void verifyMdpa(const mesh::Mesh&, Reader&, const ExchangeVerificationLimits&, ExchangeVerificationOutcome&);
void verifyVol(const mesh::Mesh&, Reader&, const ExchangeVerificationLimits&, ExchangeVerificationOutcome&);
} // namespace paacs::io::detail
