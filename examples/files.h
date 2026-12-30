#pragma once

#include <bloom/application.h>

#include <cstddef>
#include <cstdio>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace demo {

inline constexpr std::size_t max_message_bytes = 1024 * 1024;

inline bloom::app::PreparedRing read_ring(const char* path) {
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error(std::string("Cannot open ") + path);
    return bloom::app::PreparedRing::read(file);
}

// Read one extra byte to distinguish a complete file from an oversized prefix.
// Oversized signatures count as invalid, while other oversized inputs are local errors.
inline std::optional<bloom::app::Bytes> read_bounded(const char* path, std::size_t limit) {
    bloom::app::Bytes bytes(limit + 1);
    auto* file = std::fopen(path, "rb");
    if (!file) throw std::runtime_error(std::string("Cannot open ") + path);

    // Some stream implementations report read errors as EOF.
    const auto count = std::fread(bytes.data(), 1, bytes.size(), file);
    const auto error = std::ferror(file);
    if (std::fclose(file) != 0 || error)
        throw std::runtime_error(std::string("Cannot read ") + path);
    if (count > limit) return std::nullopt;
    bytes.resize(count);
    return bytes;
}

inline bloom::app::Bytes read_file(const char* path, std::size_t limit) {
    auto bytes = read_bounded(path, limit);
    if (!bytes) throw std::runtime_error(std::string("File too large: ") + path);
    return std::move(*bytes);
}

} // namespace demo
