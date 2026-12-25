#include "bloom/arith.h"

#include <algorithm>
#include <thread>

namespace bloom {

Poly poly_add(const Poly& a, const Poly& b) {
    Poly c;
    for (std::size_t i = 0; i < D; i++) c[i] = add_q(a[i], b[i]);
    return c;
}

Poly poly_sub(const Poly& a, const Poly& b) {
    Poly c;
    for (std::size_t i = 0; i < D; i++) c[i] = sub_q(a[i], b[i]);
    return c;
}

Poly poly_scale(const Poly& a, uint32_t s) {
    Poly c;
    for (std::size_t i = 0; i < D; i++) c[i] = mul_q(a[i], s);
    return c;
}

Poly sigma(const Poly& a) {
    Poly c;
    c[0] = a[0];
    for (std::size_t i = 1; i < D; i++) c[D - i] = sub_q(0, a[i]); // X^i -> X^-i = -X^(D-i)
    return c;
}

Poly mul_xk(const Poly& a, std::size_t k) {
    Poly c;
    for (std::size_t i = 0; i < D; i++) {
        std::size_t j = (i + k) % (2 * D);
        if (j < D) c[j] = a[i]; else c[j - D] = sub_q(0, a[i]);
    }
    return c;
}

Poly poly_mul(const Poly& a, const Poly& b) {
    // pos/neg: sums of a_i*b_j landing on X^k with sign +1 / -1 (X^64 = -1). Each < 64 * 2^64.
    unsigned __int128 pos[D] = {}, neg[D] = {};
    for (std::size_t i = 0; i < D; i++)
        for (std::size_t j = 0; j < D; j++) {
            uint64_t t = uint64_t(a[i]) * b[j];
            if (i + j < D) pos[i + j] += t; else neg[i + j - D] += t;
        }
    Poly c;
    for (std::size_t k = 0; k < D; k++) c[k] = sub_q(uint32_t(pos[k] % Q), uint32_t(neg[k] % Q));
    return c;
}

namespace {

constexpr uint32_t NP[3] = {2013265921, 1811939329, 2113929217}; // primes = 1 mod 128, < 2^31

uint32_t powmod(uint64_t b, uint64_t e, uint32_t p) {
    uint64_t r = 1;
    for (b %= p; e; e >>= 1, b = b * b % p) if (e & 1) r = r * b % p;
    return uint32_t(r);
}

struct NttTables {
    uint32_t zetas[3][D], zshoup[3][D], izetas[3][D], izshoup[3][D], ninv[3], ninv_shoup[3];
    uint32_t inv_p0_mod_p1, inv_p0p1_mod_p2, p0p1_mod_q;
    unsigned __int128 half;
    uint32_t P_mod_q;
    NttTables() {
        for (int i = 0; i < 3; i++) {
            const uint32_t p = NP[i];
            uint32_t psi = 0;
            for (uint32_t g = 2;; g++) { psi = powmod(g, (p - 1) / (2 * D), p); if (powmod(psi, D, p) == p - 1) break; }
            for (std::size_t k = 0; k < D; k++) {
                std::size_t r = 0; // 6-bit reversal
                for (int b = 0; b < 6; b++) r |= ((k >> b) & 1) << (5 - b);
                zetas[i][k] = powmod(psi, r, p);
                zshoup[i][k] = uint32_t((uint64_t(zetas[i][k]) << 32) / p);
                izetas[i][k] = p - zetas[i][k];
                izshoup[i][k] = uint32_t((uint64_t(izetas[i][k]) << 32) / p);
            }
            ninv[i] = powmod(D, p - 2, p);
            ninv_shoup[i] = uint32_t((uint64_t(ninv[i]) << 32) / p);
        }
        inv_p0_mod_p1 = powmod(NP[0], NP[1] - 2, NP[1]);
        inv_p0p1_mod_p2 = powmod(uint64_t(NP[0]) * NP[1] % NP[2], NP[2] - 2, NP[2]);
        p0p1_mod_q = uint32_t(uint64_t(NP[0]) * NP[1] % Q);
        const unsigned __int128 P = (unsigned __int128)NP[0] * NP[1] * NP[2];
        half = P / 2;
        P_mod_q = uint32_t(P % Q);
    }
};
const NttTables T;

// Shoup multiplication by a fixed w with wq = floor(w 2^32 / p): a * w mod p for a < 2^32, p < 2^31.
template <uint32_t p>
inline uint32_t mul_shoup(uint32_t a, uint32_t w, uint32_t wq) {
    const uint32_t q = uint32_t((uint64_t(a) * wq) >> 32);
    const uint32_t r = a * w - q * p;
    return r >= p ? r - p : r;
}

template <int I>
void ntt_fwd(uint32_t* a) {
    constexpr uint32_t p = NP[I];
    std::size_t k = 0;
    for (std::size_t len = D / 2; len >= 1; len >>= 1)
        for (std::size_t start = 0; start < D; start += 2 * len) {
            ++k;
            const uint32_t z = T.zetas[I][k], zq = T.zshoup[I][k];
            for (std::size_t j = start; j < start + len; j++) {
                const uint32_t t = mul_shoup<p>(a[j + len], z, zq);
                a[j + len] = a[j] >= t ? a[j] - t : a[j] + p - t;
                a[j] = a[j] + t >= p ? a[j] + t - p : a[j] + t;
            }
        }
}

template <int I>
void ntt_inv(uint32_t* a) {
    constexpr uint32_t p = NP[I];
    std::size_t k = D;
    for (std::size_t len = 1; len < D; len <<= 1)
        for (std::size_t start = 0; start < D; start += 2 * len) {
            --k;
            const uint32_t z = T.izetas[I][k], zq = T.izshoup[I][k];
            for (std::size_t j = start; j < start + len; j++) {
                const uint32_t t = a[j], u = a[j + len];
                a[j] = t + u >= p ? t + u - p : t + u;
                a[j + len] = mul_shoup<p>(t >= u ? t - u : t + p - u, z, zq);
            }
        }
    for (std::size_t j = 0; j < D; j++) a[j] = mul_shoup<p>(a[j], T.ninv[I], T.ninv_shoup[I]);
}

template <int I>
void pointwise(uint32_t* acc, const uint32_t* a, const uint32_t* b) {
    constexpr uint64_t p = NP[I];
    for (std::size_t j = 0; j < D; j++) acc[j] = uint32_t((acc[j] + uint64_t(a[j]) * b[j]) % p);
}

} // namespace

NttPoly to_ntt(const Poly& a) {
    NttPoly r;
    for (int i = 0; i < 3; i++)
        for (std::size_t j = 0; j < D; j++) { // |centred| <= q/2 < 1.2 p_i, so v + 2p (if negative) lies in [0, 2p)
            int64_t v = centered(a[j]);
            v += v < 0 ? 2 * int64_t(NP[i]) : 0;
            v -= v >= NP[i] ? NP[i] : 0;
            r.v[i][j] = uint32_t(v);
        }
    ntt_fwd<0>(r.v[0].data());
    ntt_fwd<1>(r.v[1].data());
    ntt_fwd<2>(r.v[2].data());
    return r;
}

NttPoly to_ntt_i64(const int64_t* a) {
    NttPoly r;
    for (int i = 0; i < 3; i++) {
        const int64_t p = NP[i];
        for (std::size_t j = 0; j < D; j++) { int64_t v = a[j] % p; r.v[i][j] = uint32_t(v < 0 ? v + p : v); }
    }
    ntt_fwd<0>(r.v[0].data());
    ntt_fwd<1>(r.v[1].data());
    ntt_fwd<2>(r.v[2].data());
    return r;
}

void from_ntt_i128(const NttPoly& in, __int128* out) {
    NttPoly a = in;
    ntt_inv<0>(a.v[0].data());
    ntt_inv<1>(a.v[1].data());
    ntt_inv<2>(a.v[2].data());
    const unsigned __int128 P3 = (unsigned __int128)NP[0] * NP[1] * NP[2];
    for (std::size_t j = 0; j < D; j++) { // Garner CRT, then centre
        const uint64_t r0 = a.v[0][j], r1 = a.v[1][j], r2 = a.v[2][j];
        const uint64_t t1 = (r1 + NP[1] - r0 % NP[1]) % NP[1] * T.inv_p0_mod_p1 % NP[1];
        const uint64_t x01 = r0 + uint64_t(NP[0]) * t1;
        const uint64_t t2 = (r2 + NP[2] - x01 % NP[2]) % NP[2] * T.inv_p0p1_mod_p2 % NP[2];
        const unsigned __int128 x = x01 + (unsigned __int128)NP[0] * NP[1] * t2;
        out[j] = x > T.half ? -(__int128)(P3 - x) : (__int128)x;
    }
}

std::vector<NttPoly> to_ntt(const std::vector<Poly>& v) {
    std::vector<NttPoly> out(v.size());
    for (std::size_t i = 0; i < v.size(); i++) out[i] = to_ntt(v[i]);
    return out;
}

void ntt_mul_acc(NttPoly& acc, const NttPoly& a, const NttPoly& b) {
    pointwise<0>(acc.v[0].data(), a.v[0].data(), b.v[0].data());
    pointwise<1>(acc.v[1].data(), a.v[1].data(), b.v[1].data());
    pointwise<2>(acc.v[2].data(), a.v[2].data(), b.v[2].data());
}

Poly from_ntt(const NttPoly& in) {
    NttPoly a = in;
    ntt_inv<0>(a.v[0].data());
    ntt_inv<1>(a.v[1].data());
    ntt_inv<2>(a.v[2].data());
    Poly r;
    for (std::size_t j = 0; j < D; j++) { // Garner CRT, then centre and reduce mod q
        const uint64_t r0 = a.v[0][j], r1 = a.v[1][j], r2 = a.v[2][j];
        const uint64_t t1 = (r1 + NP[1] - r0 % NP[1]) % NP[1] * T.inv_p0_mod_p1 % NP[1];
        const uint64_t x01 = r0 + uint64_t(NP[0]) * t1; // < p0 p1 < 2^62
        const uint64_t t2 = (r2 + NP[2] - x01 % NP[2]) % NP[2] * T.inv_p0p1_mod_p2 % NP[2];
        const unsigned __int128 x = x01 + (unsigned __int128)NP[0] * NP[1] * t2;
        const uint32_t xq = uint32_t((x01 % Q + uint64_t(T.p0p1_mod_q) * t2) % Q);
        r[j] = x > T.half ? sub_q(xq, T.P_mod_q) : xq;
    }
    return r;
}


namespace {

unsigned fold_threads = 1;
constexpr std::size_t MAXLEN = 768, CHUNK = 128; // up to 12-polynomial columns (PQ Spark)

// Centred phi (|phi| <= p/2) against the byte halves of a column: each sum over a chunk of 128 is below
// 128 * 2^15 * 2^8 = 2^30, so int32 accumulators suffice and the int16 x int16 -> int32 pattern vectorises (pmaddwd).
inline void dots(const int16_t* ph, std::size_t rows, std::size_t len, const uint16_t* col, uint16_t* out,
                 std::size_t stride) {
    int16_t lo[MAXLEN], hi[MAXLEN];
    for (std::size_t r = 0; r < len; r++) { lo[r] = int16_t(col[r] & 0xff); hi[r] = int16_t(col[r] >> 8); }
    for (std::size_t i = 0; i < rows; i++) {
        const int16_t* f = ph + i * len;
        int64_t tot = 0;
        if (len <= CHUNK) { // the ring-signature case: one tight loop
            int32_t a = 0, b = 0;
            for (std::size_t r = 0; r < len; r++) { a += int32_t(f[r]) * lo[r]; b += int32_t(f[r]) * hi[r]; }
            tot = int64_t(b) * 256 + a;
        } else {
            for (std::size_t r0 = 0; r0 < len; r0 += CHUNK) {
                const std::size_t r1 = std::min(len, r0 + CHUNK);
                int32_t a = 0, b = 0;
                for (std::size_t r = r0; r < r1; r++) { a += int32_t(f[r]) * lo[r]; b += int32_t(f[r]) * hi[r]; }
                tot += int64_t(b) * 256 + a;
            }
        }
        const int64_t v = tot % int64_t(P);
        out[i * stride] = uint16_t(v < 0 ? v + P : v);
    }
}

std::vector<int16_t> centre(std::span<const uint16_t> phi) {
    std::vector<int16_t> c(phi.size());
    for (std::size_t i = 0; i < phi.size(); i++) c[i] = int16_t(phi[i] > P / 2 ? int32_t(phi[i]) - int32_t(P) : phi[i]);
    return c;
}

template <class F>
void parallel_for(std::size_t n, const F& f) {
    const std::size_t t = std::min<std::size_t>(fold_threads, n / 512 + 1);
    if (t <= 1) { f(0, n); return; }
    std::vector<std::thread> pool;
    for (std::size_t i = 0; i < t; i++) pool.emplace_back([&, i] { f(n * i / t, n * (i + 1) / t); });
    for (auto& th : pool) th.join();
}

} // namespace

void set_fold_threads(unsigned n) { fold_threads = n ? n : 1; }

std::vector<uint16_t> fold(std::span<const uint16_t> phi, std::size_t rows, std::span<const uint16_t> cols, std::size_t len) {
    const std::size_t ncols = cols.size() / len;
    const auto ph = centre(phi);
    std::vector<uint16_t> out(rows * ncols);
    parallel_for(ncols, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t c = lo; c < hi; c++) dots(ph.data(), rows, len, &cols[c * len], &out[c], ncols);
    });
    return out;
}

std::vector<uint16_t> fold_step(std::span<const uint16_t> phi, std::span<const uint16_t> cols, std::size_t len) {
    constexpr std::size_t L = 8, DT = 8;
    const std::size_t M = cols.size() / len / DT;
    const auto ph = centre(phi);
    std::vector<uint16_t> out(M * L * DT);
    parallel_for(M, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t r = lo; r < hi; r++)
            for (std::size_t a = 0; a < DT; a++) dots(ph.data(), L, len, &cols[(a * M + r) * len], &out[r * L * DT + a], DT);
    });
    return out;
}

} // namespace bloom
