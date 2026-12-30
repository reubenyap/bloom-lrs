// Private adapters between the owning research API and the application file format.
#pragma once
#include "bloom/lrs.h"

#include <atomic>
#include <optional>
#include <span>

namespace bloom::detail {

// All ones at the selected position, zero elsewhere. Keep the mask opaque
// to GCC/Clang so both signing APIs scan in order.
inline uint32_t selection_mask(std::size_t position, std::size_t selected) {
    uint32_t mask = 0u - uint32_t(position == selected);
    __asm__ __volatile__("" : "+r"(mask));
    return mask;
}

// The returned proof vector starts with the supplied prefix, followed by the raw proof.
std::optional<Signature> sign_with_prefix(const PublicParams& pp, const Ring& ring, const Seed& digest,
                                         std::size_t index, const SecretKey& sk, std::span<const uint8_t> msg,
                                         const Seed& rnd, std::vector<uint8_t> prefix, SignStats* stats,
                                         std::optional<unsigned> max_attempts = {},
                                         const std::atomic_bool* cancel = nullptr);

// Both fields are borrowed only for the duration of verify_view.
struct SignatureView {
    const std::vector<uint16_t>& tag;
    std::span<const uint8_t> proof;
};
bool verify_view(const PublicParams& pp, const Ring& ring, const Seed& digest,
                 std::span<const uint8_t> msg, SignatureView sig);

} // namespace bloom::detail
