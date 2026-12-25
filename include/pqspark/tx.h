// PQ Spark transaction proof: one BLOOM/LNP22 proof for every input, output and the balance of a transaction.
// Spec: "PQ Spark protocol" (The transaction proof; Encodings, hashing and sampling); soundness document,
// sections "The protocol Pi_tx and its move order" and "Base case and the sign transform".
// Research code: not constant time, not audited. See README.md, "PQ Spark transaction proof", for what is
// implemented and where it departs from the spec.
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "bloom/arith.h"

namespace pqspark {

using bloom::D;
inline constexpr uint32_t P = 65437;             // coin modulus p
inline constexpr unsigned K = 3;                 // recursion depth
inline constexpr std::size_t N = std::size_t(64) << (3 * K); // anonymity set size 2^15
inline constexpr std::size_t COL = 12;           // polynomials per column: P (2), C (2), c_j (8)
inline constexpr std::size_t MAX_IN = 8, MAX_OUT = 16; // 8-input transactions take at most 15 outputs (143 shapes)
inline constexpr std::size_t NS = 13, NNK = 8, NDELTA = 13, NR = 17; // polynomials in s, nk, delta, r (amendment 1)

using PolyP = std::array<uint16_t, D>; // element of R_p, coefficients < p
using Bits = std::array<uint8_t, D>;   // binary polynomial
using Hash = std::array<uint8_t, 32>;

struct Coin { std::array<PolyP, 2> P, C; };
struct SpendKey { std::array<Bits, NS> s; std::array<Bits, NNK> nk; };
struct CoinSecret { std::array<Bits, NDELTA> delta; std::array<Bits, NR> r; uint64_t v = 0; };

// (P, C) = Coin(s, nk, delta, r, bits(v)) mod p.
Coin make_coin(const SpendKey& key, const CoinSecret& cs);
// c_j = H_c(P_j, C_j) in R_p^8.
std::array<PolyP, 8> hash_c(const Coin& coin);
// nf = floor((<c, nk> mod p) / g), coefficients in [0, 42].
using Nullifier = std::array<uint8_t, D>;
Nullifier nullifier(const std::array<PolyP, 8>& c, const std::array<Bits, 8>& nk);

// One anonymity set: N columns (P_j, C_j, c_j), padded by repetition, and the digest of its coins.
struct AnonSet {
    std::vector<uint16_t> cols; // N * COL * D coefficients, column after column
    Hash digest{};
};
AnonSet build_set(uint32_t group, std::span<const Coin> coins); // 1 <= coins.size() <= N

struct TxStatement {
    std::vector<const AnonSet*> sets;           // one per input
    std::vector<Nullifier> nfs;                 // one per input
    std::vector<std::array<PolyP, 2>> outs;     // C of every output
    bool a_negative = false;                    // public amount a = fee + transparent out - transparent in
    uint64_t a_abs = 0;
    Hash tx_digest{};
};

struct TxWitness {
    SpendKey key;
    struct In { std::size_t index; CoinSecret coin; };  // position in the set and the coin's opening
    struct Out { uint64_t v; std::array<Bits, NR> r; };
    std::vector<In> ins;
    std::vector<Out> outs;
};

struct ProveStats {
    unsigned attempts = 0;
    unsigned rej_shift = 0, rej_joint = 0, rej_z2 = 0, rej_norm = 0; // why attempts were discarded
    std::size_t unpadded = 0; // proof bytes before the zero padding to the shape's fixed length
    unsigned rej_len = 0;      // attempts whose proof did not fit that length
    uint64_t hint_abs[4] = {}; // hint coefficients with |h| = 0, 1, 2, 3 or more (all attempts that reach the hint)
    bool check_relations = false; // also evaluate every statement on the witness and throw if one fails
};

// Throws std::invalid_argument if the witness does not satisfy the statement's shape or balance.
std::vector<uint8_t> prove(const TxStatement& st, const TxWitness& w, const Hash& rnd, ProveStats* stats = nullptr);
bool verify(const TxStatement& st, std::span<const uint8_t> proof);

// Expands and caches the commitment keys of a shape (prove and verify do this on first use).
void warm_keys(std::size_t n_in, std::size_t n_out);

namespace detail { // exposed for test vectors against pqspark_ref.py
std::array<int8_t, D> fs_challenge_c(uint8_t round, std::span<const uint8_t> x_enc, const std::vector<std::vector<uint8_t>>& msgs);
Hash set_digest_of(uint32_t group, std::span<const Coin> coins);
// True if the bytes are the one valid encoding of some proof of this shape (length, ranges, code words, padding).
bool well_formed(std::size_t n_in, std::size_t n_out, std::span<const uint8_t> proof);
}

} // namespace pqspark
