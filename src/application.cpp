#include "bloom/application.h"
#include "proof_io.h"
#include "wipe.h"

#include <algorithm>
#include <cerrno>
#include <istream>
#include <stdexcept>
#include <system_error>
#include <utility>

#include <sys/random.h>
#include <unistd.h>

namespace bloom::app {
namespace {

using View = std::span<const std::uint8_t>;
using Header = std::array<std::uint8_t, header_size>;
constexpr Header header(std::uint8_t kind, Profile profile) {
    return {'B', 'L', 'R', 'S', format_version, kind, std::uint8_t(profile), 0};
}
// Both profiles use the original Set I keys and backup encoding.
constexpr auto wallet_header = header(1, Profile::ring_512);
constexpr auto ring_header(Profile profile) { return header(2, profile); }
constexpr auto sig_header(Profile profile) { return header(3, profile); }
constexpr std::size_t width = 2 * D; // Set I has n = nB = 2.
constexpr std::size_t length_offset = header_size + tag_size;
static_assert(tag_size == 2 * width);
static_assert(wallet_size == header_size + Seed{}.size());

template<unsigned K>
const PublicParams& parameters() {
    static const auto pp = setup(make_params(1, K, true), Seed{'B', 'L', 'R', 'S', 1});
    return pp;
}

const PublicParams& parameters(Profile profile) {
    switch (profile) {
    case Profile::ring_512: return parameters<1>();
    case Profile::ring_4096: return parameters<2>();
    }
    throw std::invalid_argument("Unknown ring profile");
}

void randomize(Seed& seed) {
    if (::getentropy(seed.data(), seed.size()) != 0)
        throw std::system_error(errno, std::generic_category(), "getentropy");
}

bool matches(View bytes, const Header& header) {
    return bytes.size() >= header.size() && std::equal(header.begin(), header.end(), bytes.begin());
}

Bytes frame(const Header& header, std::size_t total) {
    Bytes out(total);
    std::copy(header.begin(), header.end(), out.begin());
    return out;
}

void pack(std::span<const std::uint16_t> coefficients, std::span<std::uint8_t> bytes) {
    if (bytes.size() != 2 * coefficients.size()) throw std::logic_error("Unexpected coefficient count");
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        bytes[2 * i] = std::uint8_t(coefficients[i]);
        bytes[2 * i + 1] = std::uint8_t(coefficients[i] >> 8);
    }
}

bool unpack(View bytes, std::span<std::uint16_t> coefficients) {
    if (bytes.size() != 2 * coefficients.size()) return false;
    for (std::size_t i = 0; i < coefficients.size(); ++i) {
        const auto c = std::uint16_t(bytes[2 * i] | (bytes[2 * i + 1] << 8));
        if (c >= P) return false;
        coefficients[i] = c;
    }
    return true;
}

} // namespace

void clear_secret(std::span<std::uint8_t> bytes) noexcept { detail::wipe(bytes); }

struct SigningKey::Material {
    Seed seed{};
    KeyPair pair;
    ~Material() { detail::wipe(seed); }
};

SigningKey::SigningKey(std::unique_ptr<Material> key) : key_(std::move(key)) {
    key_->pair = keygen(parameters(Profile::ring_512), key_->seed);
}

SigningKey::SigningKey(SigningKey&&) noexcept = default;
SigningKey& SigningKey::operator=(SigningKey&&) noexcept = default;
SigningKey::~SigningKey() = default;

const SigningKey::Material& SigningKey::material() const {
    if (!key_) throw std::logic_error("Signing key was moved");
    return *key_;
}

SigningKey SigningKey::generate() {
    auto key = std::make_unique<Material>();
    randomize(key->seed);
    return SigningKey(std::move(key));
}

SigningKey SigningKey::restore(View backup) {
    if (backup.size() != wallet_size || !matches(backup, wallet_header))
        throw std::invalid_argument("Invalid wallet backup");
    auto key = std::make_unique<Material>();
    std::copy(backup.begin() + header_size, backup.end(), key->seed.begin());
    return SigningKey(std::move(key));
}

Bytes SigningKey::backup() const {
    const auto& seed = material().seed;
    auto out = frame(wallet_header, wallet_size);
    std::copy(seed.begin(), seed.end(), out.begin() + header_size);
    return out;
}

PublicKey SigningKey::public_key() const {
    PublicKey out;
    pack(material().pair.pk, out);
    return out;
}

struct PreparedRing::State {
    Profile profile;
    Ring ring;
    Seed digest;
};

PreparedRing::PreparedRing(std::shared_ptr<const State> state) : state_(std::move(state)) {}

Profile PreparedRing::profile() const noexcept { return state_->profile; }

PreparedRing PreparedRing::prepare(Profile profile, auto key_at) {
    const auto count = key_count(profile);
    auto state = std::make_shared<State>();
    state->profile = profile;
    state->ring.nd = width;
    state->ring.coeffs.resize(count * width);

    // Each input key may be overwritten on the next read. Only keep views into the final ring.
    std::vector<std::span<const uint16_t>> keys(count);
    for (std::size_t i = 0; i < count; ++i) {
        auto point = std::span(state->ring.coeffs).subspan(i * width, width);
        const View key = key_at(i);
        if (!unpack(key, point) || std::ranges::equal(key, PublicKey{}))
            throw std::invalid_argument("Invalid public key");
        keys[i] = point;
    }

    // Sorting views leaves the digest and the signer's position in the original order.
    std::ranges::sort(keys, std::ranges::lexicographical_compare);
    if (std::ranges::adjacent_find(keys, std::ranges::equal) != keys.end())
        throw std::invalid_argument("Duplicate public key");
    state->digest = ring_digest(state->ring);
    return PreparedRing(std::move(state));
}

PreparedRing PreparedRing::from_keys(std::span<const PublicKey> keys, Profile profile) {
    if (keys.size() != key_count(profile)) throw std::invalid_argument("Wrong number of public keys");
    return prepare(profile, [&](std::size_t i) -> View { return keys[i]; });
}

PreparedRing PreparedRing::decode(View encoded, Profile profile) {
    if (encoded.size() != encoded_ring_size(profile) || !matches(encoded, ring_header(profile)))
        throw std::invalid_argument("Invalid ring encoding");
    constexpr auto size = PublicKey{}.size();
    return prepare(profile, [&](std::size_t i) { return encoded.subspan(header_size + i * size, size); });
}

PreparedRing PreparedRing::read(std::istream& input, Profile profile) {
    auto read_exact = [&](std::span<std::uint8_t> bytes) {
        input.read(reinterpret_cast<char*>(bytes.data()), bytes.size());
        if (input.bad()) throw std::ios_base::failure("Cannot read ring");
        if (!input) throw std::invalid_argument("Truncated ring");
    };
    Header header;
    read_exact(header);
    if (header != ring_header(profile)) throw std::invalid_argument("Invalid ring header");

    PublicKey key;
    auto ring = prepare(profile, [&](std::size_t) -> View {
        read_exact(key);
        return key;
    });
    if (input.peek() != std::istream::traits_type::eof()) throw std::invalid_argument("Trailing ring data");
    if (input.bad()) throw std::ios_base::failure("Cannot read ring");
    return ring;
}

Bytes PreparedRing::encode() const {
    auto out = frame(ring_header(profile()), encoded_ring_size(profile()));
    pack(state_->ring.coeffs, std::span(out).subspan(header_size));
    return out;
}

Bytes PreparedRing::sign(std::size_t index, const SigningKey& key, const Bytes& message) const {
    return sign_view(index, key, message);
}

Bytes PreparedRing::sign_view(std::size_t index, const SigningKey& key, View message) const {
    return try_sign(index, key, message, std::nullopt).value();
}

std::optional<Bytes> PreparedRing::try_sign(std::size_t index, const SigningKey& key, View message,
                                            std::optional<unsigned> max_attempts, const std::atomic_bool* cancel) const {
    const auto& pair = key.material().pair;
    const auto& ring = state_->ring;
    // Check membership without using the signer index as a memory offset.
    std::uint32_t mismatch = 0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto mask = detail::selection_mask(i, index);
        for (std::size_t j = 0; j < width; ++j)
            mismatch |= mask & (pair.pk[j] ^ ring.coeffs[i * width + j]);
    }
    if (index >= ring.size() || mismatch)
        throw std::invalid_argument("Signing key does not match ring position");
    if (max_attempts == 0 || (cancel && cancel->load())) return std::nullopt;

    Seed rnd{};
    detail::WipeOnExit clear_rnd(rnd);
    randomize(rnd);
    auto sig = detail::sign_with_prefix(parameters(profile()), ring, state_->digest, index, pair.sk, message,
                                        rnd, frame(sig_header(profile()), signature_prefix_size),
                                        nullptr, max_attempts, cancel);
    if (!sig) return std::nullopt;
    auto out = std::move(sig->proof);
    if (out.size() <= signature_prefix_size || out.size() > max_signature_bytes)
        throw std::length_error("Proof outside the application profile");
    pack(sig->tag, std::span(out).subspan(header_size, tag_size));
    const auto size = std::uint32_t(out.size() - signature_prefix_size);
    for (unsigned i = 0; i < sizeof(size); ++i)
        out[length_offset + i] = std::uint8_t(size >> (8 * i));
    return out;
}

std::optional<VerifiedTag> PreparedRing::verify(const Bytes& message, View encoded) const {
    return verify_view(message, encoded);
}

std::optional<VerifiedTag> PreparedRing::verify_view(View message, View encoded) const {
    if (encoded.size() <= signature_prefix_size || encoded.size() > max_signature_bytes ||
        !matches(encoded, sig_header(profile())))
        return std::nullopt;
    std::uint32_t size = 0;
    for (unsigned i = 0; i < sizeof(size); ++i)
        size |= std::uint32_t(encoded[length_offset + i]) << (8 * i);
    if (size != encoded.size() - signature_prefix_size) return std::nullopt;

    const auto tag = encoded.subspan(header_size, tag_size);
    std::vector<std::uint16_t> coefficients(width);
    if (!unpack(tag, coefficients)) return std::nullopt;
    const detail::SignatureView sig{coefficients, encoded.subspan(signature_prefix_size)};
    if (!detail::verify_view(parameters(profile()), state_->ring, state_->digest, message, sig)) return std::nullopt;

    std::array<std::uint8_t, tag_size> value;
    std::copy(tag.begin(), tag.end(), value.begin());
    return VerifiedTag(value);
}

} // namespace bloom::app
