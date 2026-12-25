// PQ Spark prover: discrete Gaussian sampler and bimodal rejection decision in constant time, integers only.
// Spec: "Sampler requirement" (Protocol tab). Constants and the reference emulation: tools/gen_pqspark_gauss.py.
//
// Sampler for D_{Z,sigma}, sigma^2 = N/Dn (all the prover's widths are such rationals):
//   y <- D_{Z>=0, sigma_0 = 2} by a full scan of a 192-bit cumulative table;  z <- U{0..k-1}, k = ceil(sigma/2);
//   x = k y + z;  accept with probability exp(-(x^2 / (2 sigma^2) - y^2 / 8)) <= 1  (k sigma_0 >= sigma);
//   a sign bit s, rejecting (x = 0, s = 1);  output (-1)^s x.
// Each accepted value has probability proportional to exp(-x^2 / (2 sigma^2)), exactly, if the table and the
// Bernoulli trial were exact; the fixed point makes them exact to 2^-183 (see the soundness document, Lemma Z,
// remark on the sampler). Every pass of the loop runs the same instructions on the same addresses whatever the
// secret values; how many passes there are depends only on rejected draws, never on the output.
#pragma once
#include <cstdint>
#include <cstring>

#include "pqspark/gauss_consts.h"

namespace pqspark::gauss {

using u128 = unsigned __int128;
struct Fx { uint64_t l[4]; }; // value l / 2^192, l[3] the integer part; two's complement where signed

inline constexpr Fx fx(const uint64_t (&c)[4]) { return {{c[0], c[1], c[2], c[3]}}; }
inline constexpr Fx ONE{{0, 0, 0, 1}};

inline Fx add(const Fx& a, const Fx& b) {
    Fx r; u128 c = 0;
    for (int i = 0; i < 4; i++) { c += u128(a.l[i]) + b.l[i]; r.l[i] = uint64_t(c); c >>= 64; }
    return r;
}
inline Fx sub(const Fx& a, const Fx& b) {
    Fx r; uint64_t br = 0;
    for (int i = 0; i < 4; i++) { const u128 d = u128(a.l[i]) - b.l[i] - br; r.l[i] = uint64_t(d); br = uint64_t(d >> 64) & 1; }
    return r;
}
inline uint64_t neg_mask(const Fx& a) { return 0 - (a.l[3] >> 63); }   // all ones if a < 0
inline uint64_t lt_mask(const Fx& a, const Fx& b) {                    // all ones if a < b (unsigned)
    uint64_t br = 0;
    for (int i = 0; i < 4; i++) { const u128 d = u128(a.l[i]) - b.l[i] - br; br = uint64_t(d >> 64) & 1; }
    return 0 - br;
}
inline Fx sel(uint64_t m, const Fx& a, const Fx& b) { Fx r; for (int i = 0; i < 4; i++) r.l[i] = (a.l[i] & m) | (b.l[i] & ~m); return r; }
inline Fx mul(const Fx& a, const Fx& b) { // (a b) / 2^192, truncated, mod 2^256
    uint64_t p[8] = {};
    for (int i = 0; i < 4; i++) {
        u128 c = 0;
        for (int j = 0; j < 4; j++) { c += u128(a.l[i]) * b.l[j] + p[i + j]; p[i + j] = uint64_t(c); c >>= 64; }
        p[i + 4] = uint64_t(c);
    }
    return {{p[3], p[4], p[5], p[6]}};
}

// exp(-t) for t >= 0, absolute error below 2^-183; 0 for t >= 128 (where exp(-t) < 2^-184.6).
inline Fx exp_neg(const Fx& t) {
    const uint64_t big = 0 - uint64_t((t.l[3] >> 7) != 0);
    const uint64_t hi = t.l[2] >> 58;                                     // top six fraction bits
    const Fx r{{t.l[0], t.l[1], t.l[2] & ((uint64_t(1) << 58) - 1), 0}};  // the rest, below 2^-6
    Fx acc = fx(INVF[NT]);                                                // Taylor series of exp(-r), Horner
    for (int n = NT - 1; n >= 0; n--) acc = sub(fx(INVF[n]), mul(r, acc));
    for (int j = 1; j <= 6; j++) acc = mul(acc, sel(0 - ((hi >> (6 - j)) & 1), fx(EXPF[j]), ONE));
    const uint64_t ti = t.l[3] & 127;
    for (int j = 0; j < 7; j++) acc = mul(acc, sel(0 - ((ti >> j) & 1), fx(EXP2J[j]), ONE));
    return sel(big, Fx{}, acc);
}

// floor(2^256 num / den) for 0 < num <= den (public values; the division need not be constant time).
inline Fx inv_rat(uint64_t num, uint64_t den) {
    Fx r; u128 rem = num;
    for (int i = 3; i >= 0; i--) { rem <<= 64; r.l[i] = uint64_t(rem / den); rem %= den; }
    if (num == den) r = Fx{{~0ULL, ~0ULL, ~0ULL, ~0ULL}}; // 2^256 - 1: the caller never needs 1 exactly
    return r;
}
// v * inv / 2^256 as a fixed-point value (v < 2^64), truncated.
inline Fx from_rat(uint64_t v, const Fx& inv) {
    uint64_t p[5]; u128 c = 0;
    for (int i = 0; i < 4; i++) { c += u128(v) * inv.l[i]; p[i] = uint64_t(c); c >>= 64; }
    p[4] = uint64_t(c);
    return {{p[1], p[2], p[3], p[4]}};
}
// 1/d for d in [1, 2]: nine Newton steps from 3/4 (error 2^-2 squared each step).
inline Fx recip(const Fx& d) {
    Fx w{{0, 0, 0xC000000000000000ULL, 0}};
    const Fx two{{0, 0, 0, 2}};
    for (int i = 0; i < 9; i++) w = mul(w, sub(two, mul(d, w)));
    return w;
}

template <class Rng> Fx uniform_fx(Rng& rng) { uint8_t b[24]; rng.take(b, 24); Fx u{}; std::memcpy(u.l, b, 24); return u; }
// One Bernoulli trial with success probability p (p >= 1 always succeeds): all ones on success.
template <class Rng> uint64_t bernoulli(Rng& rng, const Fx& p) { return lt_mask(uniform_fx(rng), p); }

struct Param { // D_{Z,sigma} with sigma^2 = N/Dn
    uint64_t N = 0, Dn = 1, k = 0;
    Fx inv8N{};    // 2^256 / (8 N): t = (4 Dn x^2 - N y^2) / (8 N)
    Fx invSigma2{}; // 2^256 Dn / N = 1/sigma^2 in the rejection step
};
inline Param make_param(uint64_t N, uint64_t Dn) {
    Param p;
    p.N = N; p.Dn = Dn;
    p.k = 1;
    while (u128(4) * p.k * p.k * Dn < N) p.k++; // smallest k with (2k)^2 >= sigma^2
    p.inv8N = inv_rat(1, 8 * N);
    p.invSigma2 = inv_rat(Dn, N);
    return p;
}

template <class Rng> int64_t sample(Rng& rng, const Param& P) {
    for (;;) {
        const Fx u = uniform_fx(rng);
        uint64_t y = 0;
        for (int i = 0; i < NCDT; i++) y -= lt_mask(u, fx(CDT[i])); // y = #{i : u < Pr[y > i]}
        const uint64_t z = rng.uniform(P.k);                          // U{0..k-1}: rejects on random bits only
        const uint64_t x = P.k * y + z;
        const uint64_t num = 4 * P.Dn * x * x - P.N * y * y;          // >= 0 because k sigma_0 >= sigma
        const uint64_t ok = bernoulli(rng, exp_neg(from_rat(num, P.inv8N)));
        const uint64_t s = rng.byte() & 1;
        const uint64_t zero_neg = (0 - uint64_t(((x | (0 - x)) >> 63) ^ 1)) & (0 - s); // x = 0 and s = 1
        if ((ok & ~zero_neg) == ~uint64_t(0)) return int64_t((x ^ (0 - s)) + s);
    }
}

// Block of a bimodal rejection step: <z, v>, ||v||^2 and 1/sigma^2 of that block.
struct Block { int64_t dot; uint64_t vv; Fx invSigma2; };
// Success probability rho = 1 / (M exp(-||v||^2_S / 2) cosh(<z, v>_S)) = 2 exp(||v||^2_S/2 - ln M - |a|) / (1 + exp(-2|a|))
// with a = <z, v>_S; error below 2^-180. lnM is LN_M3 or LN_M2.
inline Fx accept_prob(const Fx& lnM, const Block* b, int nb) {
    Fx a{}, h{};
    for (int i = 0; i < nb; i++) {
        const uint64_t sm = 0 - (uint64_t(b[i].dot) >> 63);
        const uint64_t mag = (uint64_t(b[i].dot) ^ sm) - sm;
        const Fx t = from_rat(mag, b[i].invSigma2);
        a = add(a, sel(sm, sub(Fx{}, t), t));
        h = add(h, from_rat(b[i].vv, b[i].invSigma2));
    }
    a = sel(neg_mask(a), sub(Fx{}, a), a);
    const Fx hh{{(h.l[0] >> 1) | (h.l[1] << 63), (h.l[1] >> 1) | (h.l[2] << 63), (h.l[2] >> 1) | (h.l[3] << 63), h.l[3] >> 1}};
    Fx e1 = sub(add(lnM, a), hh);
    e1 = sel(neg_mask(e1), Fx{}, e1);
    const Fx x = exp_neg(e1), y = exp_neg(add(a, a));
    const Fx r = mul(x, recip(add(ONE, y)));
    return add(r, r);
}

} // namespace pqspark::gauss
