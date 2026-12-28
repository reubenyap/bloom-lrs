// Correctness gates for the LRS: round trip, rejection of tampered inputs, linking.
// Usage: test_lrs [max_k]  (default 2; k = 2 is a ring of 4,096 keys)
#include <cstdio>
#include <cstdlib>

#include "bloom/lrs.h"
#include "bloom/shake.h"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iterator>

using namespace bloom;

static int failures = 0;
#define CHECK(x) do { if (!(x)) { std::printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #x); failures++; } } while (0)

static Seed seed_of(uint8_t a, uint8_t b = 0) { Seed s{}; s[0] = a; s[1] = b; return s; }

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

// Replay the fixed profile-1 signature without calling sign(). See vectors/README.md.
static void check_reference_signature() {
    const auto path = std::filesystem::path(__FILE__).parent_path() / "vectors/set1-k1.sig";
    std::ifstream file(path, std::ios::binary);
    std::array<uint8_t, 19942> bytes;
    if (!file.read(reinterpret_cast<char*>(bytes.data()), bytes.size()) || file.peek() != EOF) {
        std::fprintf(stderr, "Missing or wrong-sized reference signature: %s\n", path.string().c_str());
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
    const std::vector<uint8_t> msg = {'B', 'L', 0, 'O', 'M'};
    CHECK(verify(pp, ring, digest, msg, sig));
    CHECK(!verify(pp, ring, digest, {'B', 'L'}, sig));
    std::rotate(ring.coeffs.begin(), ring.coeffs.begin() + ring.nd, ring.coeffs.end());
    CHECK(!verify(pp, ring, ring_digest(ring), msg, sig));
}

int main(int argc, char** argv) {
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
                Signature bad = s1;
                bad.proof[bad.proof.size() / 2] ^= 4;
                CHECK(!verify(pp, ring, dg, msg, bad));
                bad = s1;
                bad.tag[0] = uint16_t((bad.tag[0] + 1) % P); // a forged key image must not verify
                CHECK(!verify(pp, ring, dg, msg, bad));
                Ring other = ring;
                other.coeffs[ia * other.nd] = uint16_t((other.coeffs[ia * other.nd] + 1) % P); // signer's key removed
                CHECK(!verify(pp, other, ring_digest(other), msg, s1));
            }
        }
    }
    std::printf(failures ? "%d FAILURES\n" : "all passed\n", failures);
    return failures != 0;
}
