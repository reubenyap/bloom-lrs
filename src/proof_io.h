// Private adapters between the owning research API and the application file format.
#pragma once
#include "bloom/lrs.h"

#include <span>

namespace bloom::detail {

// The returned proof vector starts with the supplied prefix, followed by the raw proof.
Signature sign_with_prefix(const PublicParams& pp, const Ring& ring, const Seed& digest,
                           std::size_t index, const SecretKey& sk, const std::vector<uint8_t>& msg,
                           const Seed& rnd, std::vector<uint8_t> prefix, SignStats* stats = nullptr);

// Both fields are borrowed only for the duration of verify_view.
struct SignatureView {
    const std::vector<uint16_t>& tag;
    std::span<const uint8_t> proof;
};
bool verify_view(const PublicParams& pp, const Ring& ring, const Seed& digest,
                 const std::vector<uint8_t>& msg, SignatureView sig);

} // namespace bloom::detail
