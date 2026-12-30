// Correctness gates for the LRS: round trip, rejection of tampered inputs, linking.
// Usage: test_lrs [max_k]  (default 2; k = 2 is a ring of 4,096 keys)
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "../src/gaussian.h"
#include "../src/proof_io.h"
#include "../src/wipe.h"
#include "bloom/lrs.h"
#include "hex.h"

#include <array>
#include <fstream>
#include <iterator>

using namespace bloom;

static int failures = 0;
#define CHECK(x) do { if (!(x)) { std::printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #x); failures++; } } while (0)

static Seed seed_of(uint8_t a, uint8_t b = 0) { Seed s{}; s[0] = a; s[1] = b; return s; }

static void check_gaussian() {
    using namespace bloom::gaussian;
    const auto p = make_params(1, 1, true);
    const Width w1(p.s1sq), w2(p.s2sq), w3(p.s3sq);
    // SHAKE128 and the discrete weights computed independently with Python Decimal.
    Shake128 rng(seed_of(42));
    std::array<int64_t, 64> out;
    CHECK(sample(rng, w1, out));
    CHECK(out[0] == -1157 && out[1] == -1928 && out[2] == -1576 && out[63] == -247);

    // High 64 fraction bits of the two probabilities. The joint dot products oppose.
    const Block b1{14478912, 7239456, w1.inv}, b2{-55996416, 27998208, w2.inv};
    const Block b3{-173050, 86524, w3.inv};
    CHECK(probability(LN_M13, {b1, b3}).l[2] == 0x8ce2ed63c3b585d8ULL);
    CHECK(probability(LN_M2, {b2}).l[2] == 0xb5c9b4ea6085ae9dULL);

    // Force every proposal to fail. Both final draws must run even on rejection.
    struct Stream {
        std::size_t bytes = 0;
        Shake128* tail = nullptr;
        void squeeze(std::span<uint8_t> b) {
            if (tail && bytes >= 128 * 52) tail->squeeze(b);
            else std::ranges::fill(b, 0xff);
            bytes += b.size();
        }
    } stream;
    CHECK(!sample(stream, w1, out));
    CHECK(stream.bytes == 128 * 52);
    CHECK(!accept(stream, b1, b2, b3));
    CHECK(stream.bytes == 128 * 52 + 48);

    // Only the worker underfills. The caller still draws its known-good block.
    Shake128 tail(seed_of(42));
    Stream mixed{0, &tail};
    std::array<int64_t, 128> pair;
    CHECK(!sample(mixed, w1, pair, 3));
    CHECK(mixed.bytes == 2 * 128 * 52);
    CHECK(pair[64] == -1157 && pair[127] == -247);
}

static void check_cleanup() {
    // Inspect live storage after the guard goes out of scope.
    std::vector<uint8_t> bytes;
    bytes.reserve(32);
    {
        detail::WipeOnExit clear(bytes);
        bytes.resize(32, 0xff);
    }
    CHECK(bytes == std::vector<uint8_t>(32));

    SecretKey key{std::vector<uint8_t>(32, 1)};
    const auto copy = key;
    key.wipe();
    CHECK(key.s == std::vector<uint8_t>(32));
    CHECK(copy.s == std::vector<uint8_t>(32, 1));
    key = copy;
    SecretKey moved;
    moved = std::move(key);
    CHECK(moved.s == copy.s);

    Poly p;
    p.fill(42);
    try {
        detail::WipeOnExit clear(p);
        throw std::runtime_error("test");
    } catch (const std::runtime_error&) {}
    CHECK(p == Poly{});

    uint64_t scratch[2] = {};
    for (int attempt = 0; attempt < 2; ++attempt) {
        detail::WipeOnExit clear(scratch);
        CHECK(scratch[0] == 0 && scratch[1] == 0);
        scratch[0] = scratch[1] = 42;
        if (attempt == 0) continue;
    }
    CHECK(scratch[0] == 0 && scratch[1] == 0);
}

// Ring of N keys: real key pairs at `real` positions, uniform pseudo-random public keys elsewhere
// (indistinguishable from real ones under kMLWE, and verification never looks at secrets).
static Ring make_ring(const PublicParams& pp, const std::vector<std::pair<std::size_t, const KeyPair*>>& real) {
    const std::size_t nd = pp.prm.n * D, N = pp.prm.N();
    Ring ring{nd, std::vector<uint16_t>(N * nd)};
    const uint8_t in[] = {'r', 'i', 'n', 'g'};
    Shake128 x(in);
    for (auto& c : ring.coeffs) c = uint16_t(x.uniform_mod(P));
    for (auto& [i, kp] : real) std::copy(kp->pk.begin(), kp->pk.end(), ring.coeffs.begin() + i * nd);
    return ring;
}

// Replay the historical signature first, then check the current signer. See vectors/README.md.
static void check_reference_signature() {
    constexpr auto path = "tests/vectors/set1-k1.sig";
    std::ifstream file(path, std::ios::binary);
    std::array<uint8_t, 19942> bytes;
    if (!file.read(reinterpret_cast<char*>(bytes.data()), bytes.size()) || file.peek() != EOF) {
        std::fprintf(stderr, "Missing or wrong-sized reference signature: %s\n", path);
        ++failures;
        return;
    }

    // Check the exact header and length of this fixture. The tag is 128 little-endian words.
    constexpr uint8_t header[] = {'B', 'L', 'R', 'S', 1, 3, 1, 0};
    constexpr uint8_t length[] = {0xda, 0x4c, 0, 0}; // 19,674 proof bytes
    CHECK(std::equal(std::begin(header), std::end(header), bytes.begin()));
    CHECK(std::equal(std::begin(length), std::end(length), bytes.begin() + 264));
    Signature sig;
    for (std::size_t i = 8; i < 264; i += 2)
        sig.tag.push_back(uint16_t(bytes[i] | (bytes[i + 1] << 8)));
    sig.proof.assign(bytes.begin() + 268, bytes.end());

    const auto pp = setup(make_params(1, 1, true), Seed{'B', 'L', 'R', 'S', 1});
    Ring ring{pp.prm.n * D, {}};
    for (unsigned i = 1; i <= 512; ++i) {
        const auto key = keygen(pp, seed_of(uint8_t(i), uint8_t(i >> 8)));
        ring.coeffs.insert(ring.coeffs.end(), key.pk.begin(), key.pk.end());
    }
    const auto digest = ring_digest(ring);
    CHECK(hex(digest) == "f96916e644d69511e3efc384866963d9b36e5db9410fdd3afde6ae386a135d38");
    const std::vector<uint8_t> msg = {'B', 'L', 0, 'O', 'M'};
    CHECK(verify(pp, ring, digest, msg, sig));
    CHECK(!verify(pp, ring, digest, {'B', 'L'}, sig));

    // Public test randomness only. The proof changed with the sampler, the tag stayed fixed.
    const auto signer = keygen(pp, seed_of(172));
    const auto current = sign(pp, ring, digest, 171, signer.sk, msg, seed_of(42));
    CHECK(current.tag == sig.tag);
    CHECK(shake_hex(current.proof) == "dedab99a2ba2d3b56f3d5f8864225a3a711d431e9c514f8154c4dc57bd46cc78");
    CHECK(verify(pp, ring, digest, msg, current));

    std::rotate(ring.coeffs.begin(), ring.coeffs.begin() + ring.nd, ring.coeffs.end());
    CHECK(!verify(pp, ring, ring_digest(ring), msg, sig));
}

int main(int argc, char** argv) {
    check_cleanup();
    check_gaussian();
    const unsigned max_k = argc > 1 ? unsigned(std::atoi(argv[1])) : 2;
    const std::vector<uint8_t> msg = {'h', 'i'}, msg2 = {'h', 'o'};
    if (max_k >= 1) check_reference_signature();
    for (int set : {0, 1, 2}) {
        for (unsigned k = 0; k <= max_k; k++) {
            for (bool sec128 : {false, true}) {
                const PublicParams pp = setup(make_params(set, k, sec128), seed_of(7));
                const KeyPair alice = keygen(pp, seed_of(1)), bob = keygen(pp, seed_of(2));
                const std::size_t N = pp.prm.N(), ia = N / 3, ib = N - 1;
                const Ring ring = make_ring(pp, {{ia, &alice}, {ib, &bob}});
                const Seed dg = ring_digest(ring);

                SignStats st;
                const Signature s1 = sign(pp, ring, dg, ia, alice.sk, msg, seed_of(9, 1), &st);
                const Signature s2 = sign(pp, ring, dg, ia, alice.sk, msg2, seed_of(9, 2));
                const Signature s3 = sign(pp, ring, dg, ib, bob.sk, msg, seed_of(9, 3));
                std::printf("set=%d k=%u sec128=%d N=%zu proof=%zu B sig=%zu B attempts=%u\n", set, k, sec128, N,
                            s1.proof.size(), s1.size(), st.attempts);
                CHECK(verify(pp, ring, dg, msg, s1));
                CHECK(verify(pp, ring, dg, msg2, s2));
                CHECK(verify(pp, ring, dg, msg, s3));
                CHECK(!verify(pp, ring, dg, msg2, s1)); // wrong message
                CHECK(link(s1, s2));                   // same key, different messages
                CHECK(!link(s1, s3));                  // different keys
                if (set == 1 && k == 1 && sec128) {
                    // Replay the same stream with the budget just below and exactly at success.
                    SignStats limited;
                    auto run = [&](unsigned limit, std::stop_token stop = {}) {
                        return detail::sign_with_prefix(pp, ring, dg, ia, alice.sk, msg, seed_of(9, 1),
                                                        {}, &limited, limit, stop);
                    };
                    CHECK(st.attempts > 1);
                    CHECK(!run(st.attempts - 1) && limited.attempts == st.attempts - 1);
                    const auto exact = run(st.attempts);
                    CHECK(exact && exact->proof == s1.proof && exact->tag == s1.tag);
                    std::stop_source stopped;
                    stopped.request_stop();
                    CHECK(!run(st.attempts, stopped.get_token()) && limited.attempts == 0);
                }
                if (set == 1 && k == 2) { // parallel fold and uneven Gaussian partitions
                    set_fold_threads(2);
                    CHECK(verify(pp, ring, dg, msg, s1));
                    set_fold_threads(1);
                    for (unsigned threads : {1, 2, 3, 8}) {
                        set_signing_threads(threads);
                        SignStats stats;
                        const auto sig = sign(pp, ring, dg, ia, alice.sk, msg, seed_of(9, 1), &stats);
                        CHECK(sig.tag == s1.tag && sig.proof == s1.proof);
                        CHECK(stats.attempts == st.attempts);
                        CHECK(verify(pp, ring, dg, msg, sig));
                    }
                    set_signing_threads(0);
                }
                // The last selector wraps from 63 to 0 as the previous digit advances.
                if (set == 1 && k == 1) {
                    for (std::size_t pos : {0, 63, 64}) {
                        const Ring placed = make_ring(pp, {{pos, &alice}});
                        const auto digest = ring_digest(placed);
                        const auto sig = sign(pp, placed, digest, pos, alice.sk, msg, seed_of(11));
                        CHECK(verify(pp, placed, digest, msg, sig));
                        CHECK(link(s1, sig));
                    }
                }
                Signature bad = s1;
                bad.proof[bad.proof.size() / 2] ^= 4;
                CHECK(!verify(pp, ring, dg, msg, bad));
                bad = s1;
                bad.tag[0] = uint16_t((bad.tag[0] + 1) % P); // a forged key image must not verify
                CHECK(!verify(pp, ring, dg, msg, bad));
                // Hedged randomness: the same rnd on another message gives unrelated masks, so already the commitment
                // tA (the first ncm polynomials of the proof) differs; on the same statement, signing is deterministic.
                const Signature r1 = sign(pp, ring, dg, ia, alice.sk, msg, seed_of(9, 9));
                const Signature r2 = sign(pp, ring, dg, ia, alice.sk, msg2, seed_of(9, 9));
                const std::size_t ta = pp.prm.ncm * D * 4;
                CHECK(!std::equal(r1.proof.begin(), r1.proof.begin() + ta, r2.proof.begin()));
                CHECK(sign(pp, ring, dg, ia, alice.sk, msg, seed_of(9, 9)).proof == r1.proof);
                CHECK(verify(pp, ring, dg, msg2, r2));

                // Key validation: ring_digest refuses the zero key and coefficients >= p.
                CHECK(valid_public_key(pp, alice.pk));
                std::vector<uint16_t> zero(alice.pk.size(), 0), big = alice.pk;
                big[3] = uint16_t(P);
                CHECK(!valid_public_key(pp, zero) && !valid_public_key(pp, big));
                for (const auto* badkey : {&zero, &big}) {
                    Ring r = ring;
                    std::copy(badkey->begin(), badkey->end(), r.coeffs.begin() + 1 * r.nd);
                    bool threw = false;
                    try { ring_digest(r); } catch (const std::invalid_argument&) { threw = true; }
                    CHECK(threw);
                }

                SecretKey bad_sk{std::vector<uint8_t>(alice.sk.s.size())};
                for (uint8_t last : {0, 2}) {
                    bad_sk.s.back() = last;
                    bool threw = false;
                    try { sign(pp, ring, dg, ia, bad_sk, msg, seed_of(10)); }
                    catch (const std::invalid_argument&) { threw = true; }
                    CHECK(threw);
                }

                Ring other = ring;
                other.coeffs[ia * other.nd] = uint16_t((other.coeffs[ia * other.nd] + 1) % P); // signer's key removed
                CHECK(!verify(pp, other, ring_digest(other), msg, s1));
            }
        }
    }
    std::printf(failures ? "%d FAILURES\n" : "all passed\n", failures);
    return failures != 0;
}
