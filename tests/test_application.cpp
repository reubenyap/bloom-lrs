// Application-level round trips. SHAKE fingerprints the public test vectors.
#include <bloom/application.h>
#include "hex.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <future>
#include <iterator>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace bloom::app;

#define CHECK(expr) do { if (!(expr)) throw std::runtime_error("failed: " #expr); } while (false)

static bool invalid(auto operation) {
    try { operation(); }
    catch (const std::invalid_argument&) { return true; }
    return false;
}

static Bytes fixture(std::size_t id) {
    Bytes bytes{'B', 'L', 'R', 'S', 1, 1, 1, 0};
    bytes.resize(8 + 32);
    bytes[8] = std::uint8_t(id);
    bytes[9] = std::uint8_t(id >> 8);
    return bytes;
}

static Bytes signature_file(const char* path) {
    std::ifstream file(path, std::ios::binary);
    CHECK(file.is_open());
    return Bytes(std::istreambuf_iterator<char>{file}, {});
}

static PreparedRing read_ring(const Bytes& bytes, Profile profile = Profile::ring_512) {
    std::istringstream input(std::string(bytes.begin(), bytes.end()));
    return PreparedRing::read(input, profile);
}

// Deliver the supplied bytes, then report a device error instead of EOF.
static void check_read_failure(const Bytes& bytes) {
    struct FailingBuffer : std::stringbuf {
        using std::stringbuf::stringbuf;
        int_type underflow() override { throw std::ios_base::failure("read failed"); }
    };
    FailingBuffer buffer(std::string(bytes.begin(), bytes.end()), std::ios::in);
    std::istream input(&buffer);
    try { PreparedRing::read(input); }
    catch (const std::ios_base::failure&) { return; }
    throw std::runtime_error("Expected a ring read error");
}

static void check_profiles(const PreparedRing& small, std::vector<PublicKey> keys) {
    constexpr auto large = Profile::ring_4096;
    static_assert(format_version == 1 && key_count(large) == 4096 && encoded_ring_size(large) == 1048584);
    CHECK(small.profile() == Profile::ring_512);
    CHECK(invalid([&] { PreparedRing::from_keys(keys, large); }));
    CHECK(invalid([&] { PreparedRing::from_keys(keys, Profile{99}); }));
    for (auto i = keys.size() + 1; i <= key_count(large); ++i)
        keys.push_back(SigningKey::restore(fixture(i)).public_key());

    auto encoded = PreparedRing::from_keys(keys, large).encode();
    CHECK(shake_hex(encoded) == "1f3cec20f3076fdc76fdd72181f8ce49bbe113cc141fa4f5bb26055b5b4645a3");
    const auto ring = PreparedRing::decode(encoded, large);
    CHECK(ring.profile() == large && read_ring(encoded, large).encode() == encoded);
    CHECK(invalid([&] { PreparedRing::decode(encoded); }));
    CHECK(invalid([&] { read_ring(encoded); }));
    encoded[6] = 1;
    CHECK(invalid([&] { PreparedRing::decode(encoded, large); }));
    CHECK(invalid([&] { read_ring(encoded, large); }));

    // The same key links across profiles. Each proof belongs to just one ring.
    const Bytes msg{'B', 'L', 0, 'O', 'M'};
    const auto first = signature_file("tests/vectors/set1-k1.sig");
    const auto second = signature_file("tests/vectors/set1-k2.sig");
    // Both readers share the same immutable snapshot.
    auto reader = std::async(std::launch::async, [small, &msg, &first] { return small.verify(msg, first); });
    const auto tag = small.verify(msg, first);
    CHECK(tag && reader.get() == tag);
    CHECK(ring.verify(msg, second) == tag);
    CHECK(!small.verify(msg, second) && !ring.verify(msg, first));
    const auto last = SigningKey::restore(fixture(keys.size()));
    auto sig = ring.sign(keys.size() - 1, last, msg);
    CHECK(sig.size() > signature_prefix_size && sig[6] == 2 && ring.verify(msg, sig));
    sig[6] = 1;
    CHECK(!ring.verify(msg, sig));
}

// A static consumer can restore a key before main runs.
static const auto early_key = SigningKey::restore(fixture(1)).public_key();

int main() try {
    const auto signer = SigningKey::restore(fixture(1));
    CHECK(early_key == signer.public_key());
    CHECK(signer.backup() == fixture(1));
    CHECK(shake_hex(signer.public_key()) == "2c7c0a5e328273014102d5a4f732720959012a561defb4cec34dee281d692b1d");
    auto backup = signer.backup();
    clear_secret(backup);
    CHECK(backup == Bytes(wallet_size));
    CHECK(signer.backup() == fixture(1));
    backup = signer.backup();
    backup[4] = 2; // unsupported version
    CHECK(invalid([&] { (void)SigningKey::restore(backup); }));
    backup = signer.backup();
    backup[6] = 2; // both profiles retain the original key format
    CHECK(invalid([&] { (void)SigningKey::restore(backup); }));
    backup = signer.backup();
    backup.pop_back();
    CHECK(invalid([&] { (void)SigningKey::restore(backup); }));

    std::vector<PublicKey> keys;
    for (std::size_t i = 1; i <= ring_size; ++i)
        keys.push_back(SigningKey::restore(fixture(i)).public_key());
    const auto ring = PreparedRing::from_keys(keys);
    auto encoded = ring.encode();
    CHECK(encoded.size() == ring_bytes);
    CHECK(shake_hex(encoded) == "dcdb8cc64ad09bea0ce5d4efbabf6da6ce3acc207cfd9490e950f9b91356719c");
    for (std::size_t i = 0; i < keys.size(); ++i)
        CHECK(std::equal(keys[i].begin(), keys[i].end(), encoded.begin() + 8 + i * keys[i].size()));
    const auto decoded = PreparedRing::decode(encoded);
    CHECK(decoded.encode() == encoded);

    check_profiles(decoded, keys);
    const auto streamed = read_ring(encoded);
    CHECK(streamed.encode() == encoded); // stream has already been destroyed
    auto short_ring = encoded;
    short_ring.pop_back();
    CHECK(invalid([&] { read_ring(short_ring); }));
    check_read_failure(short_ring); // reading the last key
    check_read_failure(encoded);    // checking for EOF after the last key
    CHECK(invalid([&] { read_ring({'B', 'L'}); }));
    auto bad_header = encoded;
    bad_header[0] = 0;
    CHECK(invalid([&] { read_ring(bad_header); }));

    auto duplicate = encoded;
    std::copy(keys.back().begin(), keys.back().end(), duplicate.begin() + 8);
    CHECK(invalid([&] { (void)PreparedRing::decode(duplicate); }));
    CHECK(invalid([&] { read_ring(duplicate); }));
    encoded.push_back(0);
    CHECK(invalid([&] { (void)PreparedRing::decode(encoded); }));
    CHECK(invalid([&] { read_ring(encoded); }));

    // Move the signer in the caller's vector. The original snapshot must remain usable.
    std::swap(keys.front(), keys.back());
    const auto reordered = PreparedRing::from_keys(keys);
    const Bytes msg{'a', 0, 0xff};
    const auto sig = ring.sign(0, signer, msg);
    const auto tag = decoded.verify(msg, sig);
    CHECK(tag && tag->bytes().size() == 256);
    CHECK(shake_hex(tag->bytes()) == "34b7b2023a6f3513c7476e3e3b4bfff04210bc7761470a7e25769f7739d4a5f2");
    CHECK(streamed.verify(msg, sig) == tag);
    // Borrow both fields from one packet, excluding the framing bytes.
    Bytes packet{0xff};
    packet.insert(packet.end(), msg.begin(), msg.end());
    packet.insert(packet.end(), sig.begin(), sig.end());
    packet.push_back(0xff);
    const auto message = std::span(packet).subspan(1, msg.size());
    const auto signature = std::span(packet).subspan(1 + msg.size(), sig.size());
    std::stop_source wallet;
    CHECK(!ring.try_sign(0, signer, message, 0));
    const auto signed_view = ring.try_sign(0, signer, message, std::nullopt, wallet.get_token());
    CHECK(signed_view && decoded.verify(msg, *signed_view) == tag);
    wallet.request_stop();
    CHECK(!ring.try_sign(0, signer, message, 1, wallet.get_token()));
    CHECK(invalid([&] { (void)ring.try_sign(1, signer, message, 0); }));
    CHECK(decoded.verify(msg, signature) == tag);
    CHECK(decoded.verify_view(message, signature) == tag);
    CHECK(decoded.verify(msg, ring.sign_view(0, signer, message)) == tag);
    CHECK(!decoded.verify_view(message.first(2), signature));
    CHECK(decoded.verify_view({}, ring.sign(0, signer, {})) == tag);
    CHECK(!reordered.verify(msg, sig));
    const auto moved = reordered.sign(ring_size - 1, signer, msg);
    const auto moved_tag = reordered.verify(msg, moved);
    CHECK(moved_tag == tag);
    std::set<VerifiedTag> seen{*tag};
    CHECK(!seen.insert(*moved_tag).second);
    const auto other = SigningKey::restore(fixture(2));
    const auto other_tag = ring.verify(msg, ring.sign(1, other, msg));
    CHECK(other_tag && seen.insert(*other_tag).second);
    CHECK(invalid([&] { (void)reordered.sign(0, signer, msg); }));
    CHECK(invalid([&] { (void)ring.sign(ring_size, signer, msg); }));

    // Header fields, tag, proof length and proof all belong to the encoded signature.
    CHECK(sig.size() > 8 + 256 + 4 && sig.size() <= max_signature_bytes);
    CHECK(std::equal(tag->bytes().begin(), tag->bytes().end(), sig.begin() + 8));
    for (auto offset : {0, 4, 5, 6, 7, 8, 8 + 256, 8 + 256 + 4}) {
        auto changed = sig;
        changed[offset] ^= 1;
        CHECK(!decoded.verify(msg, changed));
    }
    for (auto size : {header_size - 1, header_size, header_size + tag_size,
                      signature_prefix_size, sig.size() - 1})
        CHECK(!decoded.verify(msg, std::span(sig).first(size)));
    CHECK(!decoded.verify(msg, Bytes(max_signature_bytes + 1)));
    auto trailing = sig;
    trailing.push_back(0);
    CHECK(!decoded.verify(msg, trailing));

    keys.front() = keys.back();
    CHECK(invalid([&] { (void)PreparedRing::from_keys(keys); }));
    keys.front().fill(0);
    CHECK(invalid([&] { (void)PreparedRing::from_keys(keys); }));
    keys.front().fill(0xff);
    CHECK(invalid([&] { (void)PreparedRing::from_keys(keys); }));
    keys.erase(keys.begin());
    CHECK(invalid([&] { (void)PreparedRing::from_keys(keys); }));
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
