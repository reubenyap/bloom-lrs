// Correctness gates for the arithmetic core. Plain asserts; run via ctest.
#undef NDEBUG
#include <cassert>
#include <cstdio>
#include <string>

#include "bloom/lrs.h"
#include "bloom/shake.h"

using namespace bloom;

static std::string hex(std::span<const uint8_t> b) {
    std::string s;
    char t[3];
    for (uint8_t v : b) { std::snprintf(t, sizeof t, "%02x", v); s += t; }
    return s;
}

static std::string shake_hex(std::span<const uint8_t> in, std::size_t n) {
    std::vector<uint8_t> out(n);
    Shake128 x(in);
    x.squeeze(out);
    return hex(out);
}

static Poly random_poly(Shake128& x) {
    Poly a;
    for (auto& c : a) c = x.uniform_mod(Q);
    return a;
}

// Independent slow reference: reduce after every step.
static Poly mul_ref(const Poly& a, const Poly& b) {
    Poly c{};
    for (std::size_t i = 0; i < D; i++)
        for (std::size_t j = 0; j < D; j++) {
            uint32_t t = mul_q(a[i], b[j]);
            std::size_t k = (i + j) % D;
            c[k] = i + j < D ? add_q(c[k], t) : sub_q(c[k], t);
        }
    return c;
}

int main() {
    // SHAKE128 known answers (FIPS 202; checked against Python hashlib).
    assert(shake_hex({}, 32) == "7f9c2ba4e88f827d616045507605853ed73b8093f6efbc88eb1a6eacfa66ef26");
    const uint8_t abc[] = {'a', 'b', 'c'};
    assert(shake_hex(abc, 32) == "5881092dd818bf5cf8a3ddb793fbcba74097d5c526a6d35f97b83351940f2cc8");
    std::vector<uint8_t> in(200), out(200);
    for (int i = 0; i < 200; i++) in[i] = uint8_t(i); // longer than one 168-byte block
    Shake128 y(in);
    y.squeeze(out);
    assert(hex(std::span(out).subspan(168)) == "635b9775fc9cb1027c1e431756302e109614ff269d8415f43b504fbdff98605f");

    // Compare the streamed digest to the old byte encoding around 168-byte rate boundaries.
    for (std::size_t n : {1, 81, 82, 83, 165, 166, 167, 512}) {
        Ring ring{1, {}};
        std::vector<uint8_t> encoded{'r', 'i', 'n', 'g'};
        for (std::size_t i = 0; i < n; ++i) {
            const auto c = uint16_t(1 + (i * 997) % (P - 1));
            ring.coeffs.push_back(c);
            encoded.push_back(uint8_t(c));
            encoded.push_back(uint8_t(c >> 8));
        }
        Seed expected;
        Shake128(encoded).squeeze(expected);
        assert(ring_digest(ring) == expected);
    }

    Shake128 x(abc);
    for (int i = 0; i < 1000; i++) assert(x.uniform_mod(P) < P && x.uniform_mod(Q) < Q);

    // X * X^63 = X^64 = -1 in R_q.
    Poly X{}, X63{}, minus1{};
    X[1] = 1; X63[63] = 1; minus1[0] = Q - 1;
    assert(poly_mul(X, X63) == minus1);

    for (int t = 0; t < 20; t++) {
        Poly a = random_poly(x), b = random_poly(x), c = random_poly(x);
        assert(poly_mul(a, b) == mul_ref(a, b));
        assert(poly_mul(a, poly_add(b, c)) == poly_add(poly_mul(a, b), poly_mul(a, c)));
        assert(poly_mul(poly_mul(a, b), c) == poly_mul(a, poly_mul(b, c)));
        NttPoly h{};
        ntt_mul_acc(h, to_ntt(a), to_ntt(b));
        assert(from_ntt(h) == mul_ref(a, b));
    }
    // Extremes of the centred range, where the CRT reconstruction is tightest.
    for (uint32_t v : {Q / 2, Q / 2 + 1, Q - 1, 1u}) {
        Poly a, b;
        a.fill(v);
        b.fill(Q / 2 + 1);
        assert(poly_mul(a, b) == mul_ref(a, b));
        NttPoly h{};
        ntt_mul_acc(h, to_ntt(a), to_ntt(b));
        assert(from_ntt(h) == mul_ref(a, b));
        NttPoly acc{}; // 64 accumulated worst-case products
        Poly sum{};
        for (int i = 0; i < 64; i++) { ntt_mul_acc(acc, to_ntt(a), to_ntt(b)); sum = poly_add(sum, mul_ref(a, b)); }
        assert(from_ntt(acc) == sum);
    }

    // fold and fold_step against direct per-entry computations mod p.
    const std::size_t len = 128, ncols = 8 * 40;
    std::vector<uint16_t> cols(ncols * len), phi(8 * len);
    for (auto& v : cols) v = uint16_t(x.uniform_mod(P));
    for (auto& v : phi) v = uint16_t(x.uniform_mod(P));
    phi[0] = P - 1; phi[1] = P / 2; phi[2] = P / 2 + 1; cols[0] = P - 1; cols[1] = P - 1; cols[2] = 0;
    auto dot = [&](std::size_t i, std::size_t c) {
        uint64_t s = 0;
        for (std::size_t r = 0; r < len; r++) s += uint64_t(phi[i * len + r]) * cols[c * len + r];
        return uint16_t(s % P);
    };
    const auto f = fold(phi, 8, cols, len), g = fold_step(phi, cols, len);
    const std::size_t M = ncols / 8;
    for (std::size_t i = 0; i < 8; i++)
        for (std::size_t c = 0; c < ncols; c++) {
            assert(f[i * ncols + c] == dot(i, c));
            assert(g[(c % M) * 64 + i * 8 + c / M] == dot(i, c));
        }
    set_fold_threads(3);
    assert(fold(phi, 8, cols, len) == f && fold_step(phi, cols, len) == g);
    set_fold_threads(1);

    std::puts("all arithmetic tests passed");
}
