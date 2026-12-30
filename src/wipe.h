// Private cleanup for contiguous buffers of numbers and polynomial coefficients.
#pragma once

#include <cstring>
#include <span>
#include <type_traits>

namespace bloom::detail {

template<class Buffer>
void wipe(Buffer& buffer) noexcept {
    auto values = std::span(buffer);
    static_assert(std::is_trivially_copyable_v<typename decltype(values)::value_type>);
    if (values.empty()) return;
    auto bytes = std::as_writable_bytes(values);
    std::memset(bytes.data(), 0, bytes.size());
    // GCC/Clang compiler barrier. Keep the stores even just before deallocation.
    __asm__ __volatile__("" : : "r"(bytes.data()) : "memory");
}

// Reserve before filling. A reallocation would leave the old storage out of reach.
template<class Buffer>
class WipeOnExit {
    Buffer& buffer;
public:
    explicit WipeOnExit(Buffer& b) noexcept : buffer(b) {}
    WipeOnExit(const WipeOnExit&) = delete;
    ~WipeOnExit() { wipe(buffer); }
};

} // namespace bloom::detail
