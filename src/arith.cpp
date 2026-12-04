#include "bloom/arith.h"

namespace bloom {

Poly poly_add(const Poly& a, const Poly& b) {
    Poly c;
    for (std::size_t i = 0; i < D; i++) c[i] = add_q(a[i], b[i]);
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

} // namespace bloom
