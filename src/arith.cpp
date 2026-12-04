#include "bloom/arith.h"

#include <algorithm>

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

std::vector<uint32_t> fold(std::span<const uint32_t> phi, std::size_t rows, const Ring& ring) {
    const std::size_t nd = ring.nd, n = ring.size();
    std::vector<uint32_t> out(rows * n);
    // Each product < 2^32 * 2^16 = 2^48, so a uint64 sum of up to 2^16 terms cannot overflow (nd <= 128 here).
    for (std::size_t c = 0; c < n; c++) {
        const uint16_t* pk = &ring.coeffs[c * nd];
        for (std::size_t i = 0; i < rows; i++) {
            const uint32_t* f = &phi[i * nd];
            uint64_t acc = 0;
            for (std::size_t r = 0; r < nd; r++) acc += uint64_t(f[r]) * pk[r];
            out[i * n + c] = uint32_t(acc % Q);
        }
    }
    return out;
}

std::vector<uint32_t> fold32(std::span<const uint32_t> phi, std::size_t rows, std::span<const uint32_t> T) {
    const std::size_t M = T.size() / D;
    std::vector<uint32_t> out(rows * M);
    // Split T entries into 16-bit halves so each product is < 2^48 and D = 64 of them fit a uint64.
    std::vector<uint64_t> lo(M), hi(M);
    for (std::size_t i = 0; i < rows; i++) {
        std::fill(lo.begin(), lo.end(), 0);
        std::fill(hi.begin(), hi.end(), 0);
        for (std::size_t t = 0; t < D; t++) {
            const uint64_t f = phi[i * D + t];
            const uint32_t* row = &T[t * M];
            for (std::size_t c = 0; c < M; c++) { lo[c] += f * (row[c] & 0xffff); hi[c] += f * (row[c] >> 16); }
        }
        for (std::size_t c = 0; c < M; c++)
            out[i * M + c] = uint32_t(((hi[c] % Q) * 65536 + lo[c] % Q) % Q);
    }
    return out;
}

} // namespace bloom
