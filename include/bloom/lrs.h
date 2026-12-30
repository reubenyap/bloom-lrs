// Linkable ring signature from BLOOM (BLOOM.pdf, "Linkable Ring Signatures from BLOOM Using the Falafl Model").
// Proof system: LNP22 (ePrint 2022/284) Fig. 10-style base case with bimodal rejection sampling and a committed
// sign (BLOOM 2022/1307 Sec. 3.2), BLOOM Figs. 8-9 recursion for rings of N = 64 * 8^k keys.
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

#include "bloom/arith.h"

namespace bloom {

using PolyVec = std::vector<Poly>;
using Seed = std::array<uint8_t, 32>;

struct Params {
    int set = 1;          // key parameter set 0, I (1) or II (2), BLOOM.pdf Table 1
    unsigned k = 0;       // recursion depth: ring size N = 64 * 8^k
    bool sec128 = false;  // proof-system level: false = BLOOM's 2^106 convention, true = 2^128 core-SVP
    std::size_t n, nB, m; // key matrix A is n x m, tag matrix B is nB x m, over R_p
    std::size_t ncm;      // Ajtai rows of the ABDLOP commitment
    std::size_t m1, m2;   // committed short vector length (m + k + 1) and randomness length
    uint64_t s1sq, s2sq, s3sq; // squared Gaussian widths, exact integers: the verifier uses only these
    double s1, s2, s3;    // Approximate widths for callers. Sampling uses the integer squares above.
    std::size_t N() const { return std::size_t(64) << (3 * k); }
};
Params make_params(int set, unsigned k, bool sec128 = false);

struct PublicParams {
    Params prm;
    Seed seed;
    PolyVec A, B;   // key and tag matrices over R_p (coefficients < p), row-major
    PolyVec A1, A2; // ABDLOP: ncm x m1, ncm x m2
    PolyVec Bm;     // BDLOP rows x m2: [sign] [w_1..w_k] [range mask x4] [garbage x4] [quadratic garbage]
    std::vector<NttPoly> Ah, Bh, A1h, A2h, Bmh; // the same matrices in the NTT domain
};
PublicParams setup(const Params& prm, const Seed& seed);

struct SecretKey {
    std::vector<uint8_t> s; // m*d bits. Avoid resizing or replacing this buffer directly.

    SecretKey() = default;
    explicit SecretKey(std::vector<uint8_t> bits) noexcept : s(std::move(bits)) {}
    SecretKey(const SecretKey&) = default;
    SecretKey(SecretKey&&) noexcept = default;
    // The temporary clears the previous contents, including on move assignment.
    SecretKey& operator=(SecretKey other) noexcept { s.swap(other.s); return *this; }
    void wipe() noexcept; // Zero all live bytes in place, preserving the size.
    ~SecretKey() { wipe(); }
};
struct KeyPair { SecretKey sk; std::vector<uint16_t> pk; }; // pk = A s mod p, n*d coefficients
KeyPair keygen(const PublicParams& pp, const Seed& rnd);

// pk has n*d coefficients, all below p, and is not the zero key (which anyone can sign for).
bool valid_public_key(const PublicParams& pp, std::span<const uint16_t> pk);

// Collision-resistant digest of the ring, bound into every challenge. Throws std::invalid_argument if a key has a
// coefficient >= p or is zero. verify() trusts the digest it is given, so a verifier must compute it here from the
// ring it holds (Firo: once per anonymity set), never take it from the signer.
Seed ring_digest(const Ring& ring);

struct Signature {
    std::vector<uint16_t> tag;  // u = B s mod p, nB*d coefficients; the key image
    std::vector<uint8_t> proof; // serialized proof
    std::size_t size() const { return tag.size() * 2 + proof.size(); }
};

struct SignStats { unsigned attempts = 0; }; // rejection-sampling restarts, for benchmarks

// Limit sampling and folding together for subsequent sign() calls on this thread.
// Includes the caller. 1 forces serial signing, 0 restores the default (serial
// sampling and the existing set_fold_threads setting). Does not affect verify().
void set_signing_threads(unsigned n);

// index: position of the signer's key in the ring; rnd: fresh random bytes. The prover's randomness is hedged
// (derived from rnd, sk and the whole statement), so a repeated rnd does not leak the key.
Signature sign(const PublicParams& pp, const Ring& ring, const Seed& digest, std::size_t index, const SecretKey& sk,
               const std::vector<uint8_t>& msg, const Seed& rnd, SignStats* stats = nullptr);
bool verify(const PublicParams& pp, const Ring& ring, const Seed& digest, const std::vector<uint8_t>& msg,
            const Signature& sig);
inline bool link(const Signature& a, const Signature& b) { return a.tag == b.tag; }

} // namespace bloom
