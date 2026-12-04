// Arithmetic core for the BLOOM linkable ring signature (BLOOM.pdf, Sec. 1 and 6).
// R_p = Z_p[X]/(X^64+1), R_q = Z_q[X]/(X^64+1), q = q1*q2 with q1 = p.
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace bloom {

inline constexpr std::size_t D = 64;          // ring degree d
inline constexpr uint32_t P = 65437;          // key modulus p = q1, p = 5 mod 8
inline constexpr uint32_t Q2 = 65629;         // second factor of q
inline constexpr uint32_t Q = P * Q2;         // proof modulus q = 4294564873 < 2^32

// Polynomial in R_q (coefficients in [0, Q)).
using Poly = std::array<uint32_t, D>;

inline uint32_t add_q(uint32_t a, uint32_t b) { uint64_t s = uint64_t(a) + b; return uint32_t(s >= Q ? s - Q : s); }
inline uint32_t sub_q(uint32_t a, uint32_t b) { return a >= b ? a - b : uint32_t(uint64_t(a) + Q - b); }
inline uint32_t mul_q(uint32_t a, uint32_t b) { return uint32_t(uint64_t(a) * b % Q); }
inline constexpr uint32_t INV2 = (Q + 1) / 2; // 2^-1 mod q
inline int64_t centered(uint32_t x) { return x > Q / 2 ? int64_t(x) - Q : int64_t(x); } // representative in (-q/2, q/2]
inline uint32_t from_int(int64_t v) { int64_t r = v % int64_t(Q); return uint32_t(r < 0 ? r + Q : r); }

Poly poly_add(const Poly& a, const Poly& b);
Poly poly_sub(const Poly& a, const Poly& b);
Poly poly_scale(const Poly& a, uint32_t s);
Poly sigma(const Poly& a);                 // automorphism sigma_{-1}: X -> X^{-1}
Poly mul_xk(const Poly& a, std::size_t k); // a * X^k, k < 2D
// Negacyclic product in R_q.
// ponytail: schoolbook with 128-bit accumulators; Karatsuba / CRT-NTT only if profiling shows ring mults matter.
Poly poly_mul(const Poly& a, const Poly& b);

// Ring of N public keys, each nd coefficients mod p, stored key after key (the columns of T).
struct Ring {
    std::size_t nd = 0;
    std::vector<uint16_t> coeffs; // size N * nd
    std::size_t size() const { return nd ? coeffs.size() / nd : 0; }
};

// Verifier/prover's linear-in-N kernel (BLOOM Fig. 1, first recursion step):
// out[i*N + c] = <phi_i, pk_c> mod q for each of the `rows` challenge vectors phi_i in Z_q^nd.
// phi is row-major rows x nd. Cost: rows * nd * N multiply-adds.
std::vector<uint32_t> fold(std::span<const uint32_t> phi, std::size_t rows, const Ring& ring);

// Later recursion steps (BLOOM Fig. 8): T is a D x M matrix mod q, row-major.
// out[i*M + c] = <phi_i, T[:, c]> mod q for `rows` vectors phi_i in Z_q^D.
std::vector<uint32_t> fold32(std::span<const uint32_t> phi, std::size_t rows, std::span<const uint32_t> T);

} // namespace bloom
