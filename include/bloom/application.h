// Stable v1 application interface. See examples/README.md for the wire contract.
// Research code only. Backups contain unencrypted secret material.
#pragma once

#include <array>
#include <atomic>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace bloom::app {

using Bytes = std::vector<std::uint8_t>;
using PublicKey = std::array<std::uint8_t, 256>;

// Select the expected profile locally. Its value is the ring/signature wire ID.
enum class Profile : std::uint8_t { ring_512 = 1, ring_4096 = 2 };
inline constexpr std::uint8_t format_version = 1;

constexpr std::size_t key_count(Profile profile) {
    switch (profile) {
    case Profile::ring_512: return 512;
    case Profile::ring_4096: return 4096;
    }
    throw std::invalid_argument("Unknown ring profile");
}

inline constexpr std::size_t tag_size = PublicKey{}.size();
inline constexpr std::size_t header_size = 8;
inline constexpr std::size_t wallet_size = header_size + 32;
inline constexpr std::size_t signature_prefix_size = header_size + tag_size + sizeof(std::uint32_t);
inline constexpr std::size_t max_signature_bytes = signature_prefix_size + 65536;

constexpr std::size_t encoded_ring_size(Profile profile) {
    return header_size + key_count(profile) * PublicKey{}.size();
}

// Original constants describe the default profile.
inline constexpr std::size_t ring_size = key_count(Profile::ring_512);
inline constexpr std::size_t ring_bytes = encoded_ring_size(Profile::ring_512);

// Overwrite the supplied bytes in place. Clear backup copies before releasing them.
void clear_secret(std::span<std::uint8_t> bytes) noexcept;

// Move-only. Do not move or destroy a key while an operation is using it.
class SigningKey {
public:
    // Generation and signing throw std::system_error if OS randomness fails.
    static SigningKey generate();
    // Copies the seed. Invalid backup format throws std::invalid_argument.
    static SigningKey restore(std::span<const std::uint8_t> backup);
    SigningKey(SigningKey&&) noexcept;
    SigningKey& operator=(SigningKey&&) noexcept;
    ~SigningKey();

    // The caller owns this unencrypted copy of the secret seed.
    [[nodiscard]] Bytes backup() const;
    [[nodiscard]] PublicKey public_key() const;

private:
    friend class PreparedRing;
    struct Material;
    explicit SigningKey(std::unique_ptr<Material> key);
    const Material& material() const;
    std::unique_ptr<Material> key_;
};

// Tags compare across ordered snapshots and both profiles. The node owns spent state.
class VerifiedTag {
public:
    // The view borrows this tag. Keep it alive while reading the bytes.
    std::span<const std::uint8_t> bytes() const & { return value_; }
    std::span<const std::uint8_t> bytes() const && = delete;
    // Byte order lets nodes use std::set<VerifiedTag> across ring snapshots.
    auto operator<=>(const VerifiedTag&) const = default;

private:
    friend class PreparedRing;
    explicit VerifiedTag(std::array<std::uint8_t, tag_size> value) : value_(value) {}
    std::array<std::uint8_t, tag_size> value_;
};

// Copies share an immutable snapshot and its digest. Concurrent reads are supported.
// Configure the low-level fold thread count before starting concurrent operations.
class PreparedRing {
public:
    PreparedRing(const PreparedRing&) = default;
    PreparedRing& operator=(const PreparedRing&) = default;

    // All factories own the keys in order. Wrong size, malformed
    // encodings, zero keys and duplicates throw std::invalid_argument.
    static PreparedRing from_keys(std::span<const PublicKey> keys, Profile profile = Profile::ring_512);
    static PreparedRing decode(std::span<const std::uint8_t> encoded, Profile profile = Profile::ring_512);
    // Read one binary ring with the default stream exception mask. Requires EOF, never seeks.
    // Device errors throw std::ios_base::failure.
    static PreparedRing read(std::istream& input, Profile profile = Profile::ring_512);
    [[nodiscard]] Profile profile() const noexcept;
    [[nodiscard]] Bytes encode() const;

    // Returns the complete encoded signature. A mismatched key or index throws std::invalid_argument.
    [[nodiscard]] Bytes sign(std::size_t index, const SigningKey& key, const Bytes& message) const;

    // Borrows the input for this call only. Invalid signatures yield no tag.
    // Local failures propagate as exceptions.
    [[nodiscard]] std::optional<VerifiedTag> verify(const Bytes& message,
                                                   std::span<const std::uint8_t> signature) const;

    // Same operations on contiguous slices. Keep the bytes alive and unchanged
    // until the call returns. No message-sized copy is made.
    [[nodiscard]] Bytes sign_view(std::size_t index, const SigningKey& key,
                                  std::span<const std::uint8_t> message) const;
    [[nodiscard]] std::optional<VerifiedTag> verify_view(std::span<const std::uint8_t> message,
                                                        std::span<const std::uint8_t> signature) const;

    // Count the first attempt toward the limit. std::nullopt means no limit.
    // Keep the optional cancel flag alive until return. Set it to true to stop.
    // Returns no signature on exhaustion or a stop observed before an attempt.
    // An attempt already running can still succeed. Errors propagate as in sign_view.
    [[nodiscard]] std::optional<Bytes> try_sign(std::size_t index, const SigningKey& key,
                                                std::span<const std::uint8_t> message,
                                                std::optional<unsigned> max_attempts,
                                                const std::atomic_bool* cancel = nullptr) const;

private:
    static PreparedRing prepare(Profile profile, auto key_at);
    struct State;
    explicit PreparedRing(std::shared_ptr<const State> state);
    std::shared_ptr<const State> state_;
};

} // namespace bloom::app
