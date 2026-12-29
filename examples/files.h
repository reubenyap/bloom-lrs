#pragma once

#include <bloom/application.h>

#include <cstddef>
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
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error(std::string("Cannot open ") + path);

    bloom::app::Bytes bytes(limit + 1);
    file.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
    if (file.bad() || (file.fail() && !file.eof()))
        throw std::runtime_error(std::string("Cannot read ") + path);
    if (static_cast<std::size_t>(file.gcount()) > limit) return std::nullopt;
    bytes.resize(static_cast<std::size_t>(file.gcount()));
    return bytes;
}

inline bloom::app::Bytes read_file(const char* path, std::size_t limit) {
    auto bytes = read_bounded(path, limit);
    if (!bytes) throw std::runtime_error(std::string("File too large: ") + path);
    return std::move(*bytes);
}

} // namespace demo
