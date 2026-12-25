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

// R_q products via exact integer products: negacyclic NTTs modulo three 31-bit primes, CRT back to Z, then mod q.
// Centred inputs keep a sum of up to 2^14 products inside the CRT range, so matrix-vector products can
// accumulate in the NTT domain and pay one inverse transform per output.
struct NttPoly { std::array<std::array<uint32_t, D>, 3> v; };
NttPoly to_ntt(const Poly& a);
Poly from_ntt(const NttPoly& a);
void ntt_mul_acc(NttPoly& acc, const NttPoly& a, const NttPoly& b); // acc += a * b
std::vector<NttPoly> to_ntt(const std::vector<Poly>& v);
// The same exact-integer products for other moduli (PQ Spark's per-shape q up to 2^37): centred inputs with
// |a_j| < 2^62 in, centred exact result out. Sums of products must stay below 2^92 in magnitude.
NttPoly to_ntt_i64(const int64_t* a);
void from_ntt_i128(const NttPoly& a, __int128* out);

Poly poly_add(const Poly& a, const Poly& b);
Poly poly_sub(const Poly& a, const Poly& b);
Poly poly_scale(const Poly& a, uint32_t s);
Poly sigma(const Poly& a);                 // automorphism sigma_{-1}: X -> X^{-1}
Poly mul_xk(const Poly& a, std::size_t k); // a * X^k, k < 2D
// Negacyclic product in R_q. Schoolbook with 128-bit accumulators: faster than a one-off NTT round trip
// (3.7 us vs ~4.5 us); the NTT pays off where transforms are shared, as in matrix-vector products.
Poly poly_mul(const Poly& a, const Poly& b);

// Ring of N public keys, each nd coefficients mod p, stored key after key (the columns of T).
struct Ring {
    std::size_t nd = 0;
    std::vector<uint16_t> coeffs; // size N * nd
    std::size_t size() const { return nd ? coeffs.size() / nd : 0; }
};

// The linear-in-N kernels (BLOOM Figs. 8-9). The ring relation T v = A s holds mod p, so every recursion
// challenge and every folded matrix lives mod p (the proof lifts each check to mod q by a factor q2).
// Columns are contiguous, of length len <= 768; phi entries are in [0, p).

// out[i*ncols + c] = <phi_i, col_c> mod p.
std::vector<uint16_t> fold(std::span<const uint16_t> phi, std::size_t rows, std::span<const uint16_t> cols, std::size_t len);

// One recursion step with l = 8 challenges and d~ = 8: from the M columns of T_j (column a*M/8 + r, a < 8)
// to the M/8 columns of T_{j+1}: out[r*64 + i*8 + a] = <phi_i, col_{a*M/8 + r}> mod p.
std::vector<uint16_t> fold_step(std::span<const uint16_t> phi, std::span<const uint16_t> cols, std::size_t len);

void set_fold_threads(unsigned n); // default 1; the kernels split columns across threads for large rings

} // namespace bloom
