// Experimental wallet/node interface for the single demo profile in examples/README.md.
// Research code only. Backups contain unencrypted secret material.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace bloom::app {

using Bytes = std::vector<std::uint8_t>;
using PublicKey = std::array<std::uint8_t, 256>;
inline constexpr std::size_t ring_size = 512;
inline constexpr std::size_t wallet_size = 8 + 32;
inline constexpr std::size_t ring_bytes = 8 + ring_size * PublicKey{}.size();
inline constexpr std::size_t tag_size = 256;
inline constexpr std::size_t max_signature_bytes = 8 + tag_size + 4 + 65536;

class SigningKey {
public:
    // Generation and signing use the OS entropy source and throw on failure.
    static SigningKey generate();
    static SigningKey restore(std::span<const std::uint8_t> backup);
    SigningKey(SigningKey&&) noexcept;
    SigningKey& operator=(SigningKey&&) noexcept;
    ~SigningKey();

    [[nodiscard]] Bytes backup() const;
    [[nodiscard]] PublicKey public_key() const;

private:
    friend class PreparedRing;
    struct Material;
    explicit SigningKey(std::unique_ptr<Material> key);
    const Material& material() const;
    std::unique_ptr<Material> key_;
};

// Tags compare across ordered snapshots of this profile. The node owns spent state.
class VerifiedTag {
public:
    // The view is valid only while the owning tag is alive.
    std::span<const std::uint8_t> bytes() const & { return value_; }
    std::span<const std::uint8_t> bytes() const && = delete;
    bool operator==(const VerifiedTag&) const = default;

private:
    friend class PreparedRing;
    explicit VerifiedTag(std::array<std::uint8_t, tag_size> value) : value_(value) {}
    std::array<std::uint8_t, tag_size> value_;
};

// An immutable, owned snapshot of the ordered public keys and their locally computed digest.
// Invalid backups, rings, and signing inputs throw std::invalid_argument.
class PreparedRing {
public:
    PreparedRing(const PreparedRing&) = default;
    PreparedRing& operator=(const PreparedRing&) = default;
    static PreparedRing from_keys(std::span<const PublicKey> keys);
    static PreparedRing decode(std::span<const std::uint8_t> encoded);
    [[nodiscard]] Bytes encode() const;

    [[nodiscard]] Bytes sign(std::size_t index, const SigningKey& key, const Bytes& message) const;
    // A malformed or invalid signature yields no tag. Local failures propagate as exceptions.
    [[nodiscard]] std::optional<VerifiedTag> verify(const Bytes& message,
                                                   std::span<const std::uint8_t> signature) const;

private:
    struct State;
    explicit PreparedRing(std::shared_ptr<const State> state);
    std::shared_ptr<const State> state_;
};

} // namespace bloom::app
