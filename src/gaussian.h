// Private fixed-point math adapted from PR #3, include/pqspark/gauss.h at 9d244d5.
// Fx has 192 fraction bits and a 64-bit integer part. Signed values use two's complement.
#pragma once

#include "gaussian_tables.h"
#include "wipe.h"

#include <algorithm>
#include <array>
#include <cstring>
#include <future>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <vector>

namespace bloom::gaussian {

using u128 = unsigned __int128;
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
// Keep data-dependent masks opaque to GCC and Clang, as in selection_mask.
inline uint64_t opaque(uint64_t m) {
    __asm__ __volatile__("" : "+r"(m));
    return m;
}
inline Fx sel(uint64_t m, const Fx& a, const Fx& b) {
    m = opaque(m);
    Fx r;
    for (int i = 0; i < 4; i++) r.l[i] = (a.l[i] & m) | (b.l[i] & ~m);
    return r;
}
inline Fx mul(const Fx& a, const Fx& b) { // (a b) / 2^192, truncated, mod 2^256
    uint64_t p[8] = {};
    for (int i = 0; i < 4; i++) {
        u128 c = 0;
        for (int j = 0; j < 4; j++) { c += u128(a.l[i]) * b.l[j] + p[i + j]; p[i + j] = uint64_t(c); c >>= 64; }
        p[i + 4] = uint64_t(c);
    }
    return {{p[3], p[4], p[5], p[6]}};
}

// Approximate exp(-t) for t >= 0. Scan all factors, returning zero for t >= 128.
inline Fx exp_neg(const Fx& t) {
    const uint64_t big = 0 - uint64_t((t.l[3] >> 7) != 0);
    const uint64_t hi = t.l[2] >> 58;                                     // top six fraction bits
    const Fx r{{t.l[0], t.l[1], t.l[2] & ((uint64_t(1) << 58) - 1), 0}};  // the rest, below 2^-6
    Fx acc = INVF[22]; // Taylor series of exp(-r), Horner
    for (int n = 21; n >= 0; n--) acc = sub(INVF[n], mul(r, acc));
    for (int j = 0; j < 6; j++) acc = mul(acc, sel(0 - ((hi >> (5 - j)) & 1), EXPF[j], ONE));
    const uint64_t ti = t.l[3] & 127;
    for (int j = 0; j < 7; j++) acc = mul(acc, sel(0 - ((ti >> j) & 1), EXP2J[j], ONE));
    return sel(big, Fx{}, acc);
}

// Public denominators only. Precompute floor(2^256 / d) for d >= 2.
constexpr Fx inverse(uint64_t d) {
    Fx r;
    u128 rem = 1;
    for (int i = 3; i >= 0; i--) {
        rem <<= 64;
        r.l[i] = uint64_t(rem / d);
        rem %= d;
    }
    return r;
}
// v * inv / 2^256 as a fixed-point value (v < 2^64), truncated.
constexpr Fx from_rat(uint64_t v, const Fx& inv) {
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

// A uniform fraction in [0,1), in little-endian byte order on every platform.
inline Fx uniform(auto& rng) {
    std::array<uint8_t, 24> b;
    detail::WipeOnExit clear(b);
    rng.squeeze(b);
    Fx u{};
    for (std::size_t i = 0; i < b.size(); ++i) u.l[i / 8] |= uint64_t(b[i]) << (8 * (i % 8));
    return u;
}

struct Width {
    uint64_t variance, k, threshold;
    Fx inv8, inv;
    explicit Width(uint64_t v) : variance(v), k(1) {
        if (v < 2 || v > UINT32_MAX) throw std::invalid_argument("invalid Gaussian variance");
        while (4 * k * k < v) ++k; // ceil(sigma/2)
        threshold = (uint64_t(1) << 31) % k;
        inv8 = inverse(8 * v);
        inv = inverse(v);
    }
};

inline constexpr std::size_t block_size = 64, proposals = 128;

// Fixed number of proposals per 64 coefficients. Keep the first 64 accepted
// values by scanning every destination. An underfilled block invalidates the attempt.
[[nodiscard]] inline uint64_t sample(auto& rng, const Width& p, std::span<int64_t> out) {
    if (out.size() % block_size) throw std::invalid_argument("expected whole Gaussian blocks");
    uint64_t full = ~uint64_t(0);
    std::ranges::fill(out, 0);
    for (std::size_t start = 0; start < out.size(); start += block_size) {
        uint64_t count = 0;
        for (std::size_t i = 0; i < proposals; ++i) {
            const Fx u = uniform(rng);
            uint64_t y = 0;
            for (const Fx& cut : CDT) y -= lt_mask(u, cut); // weight exp(-y^2/8) for y >= 0

            // One sign bit and a 31-bit uniform word. Reject the low-product
            // remainder to obtain an unbiased offset in [0,k) without a retry loop.
            std::array<uint8_t, 4> b;
            detail::WipeOnExit clear(b);
            rng.squeeze(b);
            uint64_t word = 0;
            for (int j = 0; j < 4; ++j) word |= uint64_t(b[j]) << (8 * j);
            const uint64_t sign = word & 1, product = (word >> 1) * p.k;
            const uint64_t x = p.k * y + (product >> 31);
            const uint64_t valid = uint64_t((product & 0x7fffffff) >= p.threshold)
                                 & (uint64_t(x != 0) | (sign ^ 1)); // reject negative zero

            // Correct the base weight by exp(-(x^2/(2 sigma^2) - y^2/8)).
            const auto t = from_rat(4 * x * x - p.variance * y * y, p.inv8);
            const uint64_t keep = opaque(lt_mask(uniform(rng), exp_neg(t))) & (0 - valid);
            const uint64_t value = ((x ^ (0 - sign)) + sign) & opaque(keep);
            for (uint64_t j = 0; j < block_size; ++j)
                out[start + j] |= int64_t(value & opaque(0 - uint64_t(count == j)));
            count += keep & 1;
        }
        full &= 0 - uint64_t(count >= block_size);
    }
    return full;
}

// Only the caller advances SHAKE. Give each worker its exact slice of the serial
// stream, then sample the last slice directly while the workers finish.
[[nodiscard]] inline uint64_t sample(auto& rng, const Width& p, std::span<int64_t> out, unsigned threads) {
    constexpr std::size_t bytes_per_block = proposals * (24 + 4 + 24);
    const auto blocks = out.size() / block_size;
    const auto t = std::min<std::size_t>(threads, blocks);
    if (t <= 1 || out.size() % block_size) return sample(rng, p, out);

    struct Stream {
        std::span<const uint8_t> bytes;
        void squeeze(std::span<uint8_t> dst) {
            if (dst.size() > bytes.size()) throw std::logic_error("Gaussian stream exhausted");
            std::memcpy(dst.data(), bytes.data(), dst.size());
            bytes = bytes.subspan(dst.size());
        }
    };
    const auto split = blocks * (t - 1) / t;
    std::vector<uint8_t> bytes(split * bytes_per_block);
    detail::WipeOnExit clear(bytes);
    std::vector<std::future<uint64_t>> jobs; // joined before bytes are wiped, even on exception
    jobs.reserve(t - 1);
    for (std::size_t i = 0; i < t - 1; ++i) {
        const auto first = blocks * i / t, count = blocks * (i + 1) / t - first;
        auto chunk = std::span(bytes).subspan(first * bytes_per_block, count * bytes_per_block);
        rng.squeeze(chunk);
        auto slice = out.subspan(first * block_size, count * block_size);
        jobs.push_back(std::async(std::launch::async, [input = Stream{chunk}, slice, &p]() mutable {
            const auto ok = sample(input, p, slice);
            if (!input.bytes.empty()) throw std::logic_error("Unused Gaussian stream bytes");
            return ok;
        }));
    }
    uint64_t full = sample(rng, p, out.subspan(split * block_size));
    for (auto& job : jobs) full &= job.get();
    return full;
}

struct Block { int64_t dot; uint64_t vv; Fx inv; };

inline Block block(std::span<const int64_t> z, std::span<const int64_t> v, const Width& p) {
    Block b{0, 0, p.inv};
    for (std::size_t i = 0; i < z.size(); ++i) {
        b.dot += z[i] * v[i];
        b.vv += uint64_t(v[i] * v[i]);
    }
    return b;
}

// Bimodal acceptance 2 exp(h/2 - ln M - |a|) / (1 + exp(-2|a|)),
// where a = sum <z,v>/sigma^2 and h = sum ||v||^2/sigma^2.
// Clamp a negative argument to exp_neg to zero. The result is then >= 1.
inline Fx probability(const Fx& lnM, std::initializer_list<Block> parts) {
    Fx a{}, h{};
    for (const auto& b : parts) {
        const uint64_t sm = 0 - (uint64_t(b.dot) >> 63);
        const Fx t = from_rat((uint64_t(b.dot) ^ sm) - sm, b.inv);
        a = add(a, sel(sm, sub(Fx{}, t), t));
        h = add(h, from_rat(b.vv, b.inv));
    }
    a = sel(neg_mask(a), sub(Fx{}, a), a);
    for (int i = 0; i < 3; i++) h.l[i] = (h.l[i] >> 1) | (h.l[i + 1] << 63);
    h.l[3] >>= 1;
    const Fx e = sub(add(lnM, a), h);
    const Fx x = exp_neg(sel(neg_mask(e), Fx{}, e));
    const Fx r = mul(x, recip(add(ONE, exp_neg(add(a, a)))));
    return add(r, r);
}

// gamma1 = gamma2 = 6/5, gamma3 = 1. Sum 1/(2 gamma^2) over each group.
inline constexpr Fx LN_M13 = from_rat(61, inverse(72)), LN_M2 = from_rat(25, inverse(72));
[[nodiscard]] inline uint64_t accept(auto& rng, const Block& b1, const Block& b2, const Block& b3) {
    const Fx joint = probability(LN_M13, {b1, b3});
    const Fx second = probability(LN_M2, {b2});
    const uint64_t ok13 = opaque(lt_mask(uniform(rng), joint));
    const uint64_t ok2 = opaque(lt_mask(uniform(rng), second));
    return ok13 & ok2;
}

} // namespace bloom::gaussian
