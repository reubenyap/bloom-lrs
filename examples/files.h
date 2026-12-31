#pragma once

#include <bloom/application.h>

#include <cstddef>
#include <cstdio>
#include <istream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <string_view>
#include <utility>

namespace demo {

inline constexpr std::size_t max_message_bytes = 1024 * 1024;

// Select the expected profile locally, before opening any files.
inline bloom::app::Profile take_profile(int& argc, char**& argv) {
    using bloom::app::Profile;
    if (argc < 2 || std::string_view(argv[1]) != "--profile") return Profile::ring_512;
    const std::string_view size = argc >= 3 ? argv[2] : "";
    if (size != "512" && size != "4096")
        throw std::invalid_argument("Expected --profile 512 or --profile 4096");
    argc -= 2;
    argv += 2;
    return size == "4096" ? Profile::ring_4096 : Profile::ring_512;
}

inline auto open_input(const char* path) {
    std::unique_ptr<std::FILE, decltype(&std::fclose)> file(std::fopen(path, "rb"), std::fclose);
    if (!file) throw std::runtime_error(std::string("Cannot open ") + path);
    return file;
}

// Keep the ring streaming. std::filebuf can report a read error as clean EOF.
class RingBuffer : public std::streambuf {
public:
    explicit RingBuffer(std::FILE* file) : file_(file) {}

private:
    int_type underflow() override {
        const auto count = std::fread(data_, 1, sizeof data_, file_);
        if (std::ferror(file_)) throw std::ios_base::failure("Cannot read ring");
        if (!count) return traits_type::eof();
        setg(data_, data_, data_ + count);
        return traits_type::to_int_type(*data_);
    }

    std::FILE* file_;
    char data_[4096];
};

inline bloom::app::PreparedRing read_ring(const char* path, bloom::app::Profile profile) {
    auto file = open_input(path);
    RingBuffer buffer(file.get());
    std::istream input(&buffer);
    return bloom::app::PreparedRing::read(input, profile);
}

// Read one extra byte to distinguish a complete file from an oversized prefix.
// Oversized signatures count as invalid, while other oversized inputs are local errors.
inline std::optional<bloom::app::Bytes> read_bounded(const char* path, std::size_t limit) {
    bloom::app::Bytes bytes(limit + 1);
    auto file = open_input(path);
    const auto count = std::fread(bytes.data(), 1, bytes.size(), file.get());
    if (std::ferror(file.get())) throw std::runtime_error(std::string("Cannot read ") + path);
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
