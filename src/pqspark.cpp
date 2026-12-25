// PQ Spark transaction proof: prover and verifier. See include/pqspark/tx.h.
#include "pqspark/tx.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string_view>

#include "bloom/shake.h"
#include "pqspark/gauss.h"

namespace pqspark {
namespace {

using bloom::NttPoly;
using bloom::ntt_mul_acc;
using Poly = std::array<uint64_t, D>; // element of R_q, coefficients in [0, q)
using IPoly = std::array<int64_t, D>;

constexpr std::size_t DT = 8, L = 8;     // selector length d~ and challenges per level, L * DT = D
constexpr std::size_t LAMBDA = 8;        // Type-2 batching rows
constexpr std::size_t NG = LAMBDA / 2;   // garbage polynomials after the trace trick (LNP22 Sec. 4.4)
constexpr std::size_t RP = 256, NY = RP / D; // range-proof dimension and the polynomials holding its mask
constexpr uint32_t G_NF = 1558, K_NF = 42;   // nullifier bucket width and top bucket, g * K = p - 1
constexpr uint32_t WE[11] = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 534};
constexpr uint64_t Q2S[4] = {65629, 262261, 1044149, 2100277};
constexpr double ETA = 140, GAMMA1 = 1.2, GAMMAB = 1.2, GAMMA2 = 1.2, GAMMAE = 1.0, TBOUND = 1.64;
constexpr int KAPPA = 8;
constexpr uint16_t PROOF_VERSION = 1, PARAM_SET = 1;
constexpr uint64_t RICE_CAP = 15; // largest unary quotient of a Golomb-Rice code word (tools/gen_pqspark_shapes.py)
struct ShapeRow { // one row of the generated parameter table; every bound the verifier uses is an integer from here
    int lvl;
    std::size_t ncm, m2;
    int D;
    uint64_t gamma;
    int t1bits, w1bits, k1, kb, k2, ke, kh;
    uint64_t B1sq, Bbsq, B2sq, Besq;
    std::size_t len;
};
constexpr ShapeRow SHAPES[9][16] = {
#include "pqspark_shapes.inc"
};

// ---------- bytes, hashing, sampling (spec: Encodings, hashing and sampling) ----------

struct Bytes : std::vector<uint8_t> {
    Bytes& u8(uint64_t v) { push_back(uint8_t(v)); return *this; }
    Bytes& le(uint64_t v, int n) { for (int i = 0; i < n; i++) push_back(uint8_t(v >> (8 * i))); return *this; }
    Bytes& u16(uint64_t v) { return le(v, 2); }
    Bytes& u32(uint64_t v) { return le(v, 4); }
    Bytes& u64(uint64_t v) { return le(v, 8); }
    Bytes& raw(std::span<const uint8_t> b) { insert(end(), b.begin(), b.end()); return *this; }
    Bytes& lbl(std::string_view s) { u8(s.size()); insert(end(), s.begin(), s.end()); return *this; }
    Bytes& polyp(const PolyP& f) { for (auto c : f) u16(c); return *this; }
};

struct Xof { // SHAKE256 output read front to back as one byte stream
    bloom::Shake256 sh;
    explicit Xof(const Bytes& in) : sh(in) {}
    void take(uint8_t* out, std::size_t n) { sh.squeeze({out, n}); }
    uint8_t byte() { uint8_t b; take(&b, 1); return b; }
    uint64_t uniform(uint64_t m) { // U_m: ceil(L/8) bytes little-endian, low L = bitlen(m - 1) bits, reject >= m
        const int Lb = std::bit_width(m - 1), nb = (Lb + 7) / 8;
        const uint64_t mask = Lb == 64 ? ~uint64_t(0) : (uint64_t(1) << Lb) - 1;
        for (;;) {
            uint8_t b[8] = {};
            take(b, std::size_t(nb));
            uint64_t v = 0;
            for (int i = 0; i < nb; i++) v |= uint64_t(b[i]) << (8 * i);
            v &= mask;
            if (v < m) return v;
        }
    }
    int64_t gauss(const gauss::Param& g) { return gauss::sample(*this, g); } // exact D_{Z,sigma}, constant time (gauss.h)
};

Hash shake256_32(const Bytes& in) { Hash h; bloom::Shake256(in).squeeze(h); return h; }

// ---------- R_q with a runtime modulus q = p * q2 < 2^37 ----------

struct Rq {
    uint64_t q = 0, q2 = 0, inv2 = 0;
    int bits = 0;
    uint64_t add(uint64_t a, uint64_t b) const { const uint64_t s = a + b; return s >= q ? s - q : s; }
    uint64_t sub(uint64_t a, uint64_t b) const { return a >= b ? a - b : a + q - b; }
    uint64_t mul(uint64_t a, uint64_t b) const { return uint64_t((unsigned __int128)a * b % q); }
    int64_t centre(uint64_t x) const { return x > q / 2 ? int64_t(x) - int64_t(q) : int64_t(x); }
    uint64_t from_i(int64_t v) const { const int64_t r = v % int64_t(q); return uint64_t(r < 0 ? r + int64_t(q) : r); }
    uint64_t from_i128(__int128 v) const { const int64_t r = int64_t(v % (__int128)q); return uint64_t(r < 0 ? r + int64_t(q) : r); }

    NttPoly ntt(const Poly& a) const {
        IPoly c;
        for (std::size_t i = 0; i < D; i++) c[i] = centre(a[i]);
        return bloom::to_ntt_i64(c.data());
    }
    Poly intt(const NttPoly& a) const {
        __int128 t[D];
        bloom::from_ntt_i128(a, t);
        Poly r;
        for (std::size_t i = 0; i < D; i++) r[i] = from_i128(t[i]);
        return r;
    }
    Poly padd(const Poly& a, const Poly& b) const { Poly c; for (std::size_t i = 0; i < D; i++) c[i] = add(a[i], b[i]); return c; }
    Poly psub(const Poly& a, const Poly& b) const { Poly c; for (std::size_t i = 0; i < D; i++) c[i] = sub(a[i], b[i]); return c; }
    Poly pscale(const Poly& a, uint64_t s) const { Poly c; for (std::size_t i = 0; i < D; i++) c[i] = mul(a[i], s); return c; }
    Poly pneg(const Poly& a) const { Poly c; for (std::size_t i = 0; i < D; i++) c[i] = sub(0, a[i]); return c; }
    Poly pmul(const Poly& a, const Poly& b) const { NttPoly t{}; ntt_mul_acc(t, ntt(a), ntt(b)); return intt(t); }
    Poly sigma(const Poly& a) const { // X -> X^-1
        Poly c;
        c[0] = a[0];
        for (std::size_t i = 1; i < D; i++) c[D - i] = sub(0, a[i]);
        return c;
    }
    Poly mul_xk(const Poly& a, std::size_t k) const { // a * X^k, k < 2D
        Poly c;
        for (std::size_t i = 0; i < D; i++) {
            const std::size_t j = (i + k) % (2 * D);
            if (j < D) c[j] = a[i]; else c[j - D] = sub(0, a[i]);
        }
        return c;
    }
    Poly mul_ones(const Poly& a) const { // a * (1 + X + ... + X^63)
        uint64_t tot = 0;
        for (auto c : a) tot = add(tot, c);
        Poly r;
        uint64_t pre = 0;
        for (std::size_t j = 0; j < D; j++) { pre = add(pre, a[j]); r[j] = sub(add(pre, pre), tot); }
        return r;
    }
    Poly tr(const Poly& a) const { return pscale(padd(a, sigma(a)), inv2); } // sigma-trace (LNP22 Lemma 4.7)
    Poly constant(uint64_t v) const { Poly p{}; p[0] = v; return p; }
    // <a, x> over Z_q for coefficient vectors; products below 2^74, so a 128-bit sum of 2^50 terms cannot overflow.
    uint64_t dot(const uint64_t* a, const uint64_t* x, std::size_t n) const {
        unsigned __int128 acc = 0;
        for (std::size_t i = 0; i < n; i++) acc += (unsigned __int128)a[i] * x[i];
        return uint64_t(acc % q);
    }
};

Rq make_rq(int lvl) {
    Rq r;
    r.q2 = Q2S[lvl];
    r.q = uint64_t(P) * r.q2;
    r.inv2 = (r.q + 1) / 2;
    r.bits = std::bit_width(r.q - 1);
    return r;
}

// acc[r] += sum_j M[r * cols + j] * x[j], everything in the NTT domain (exact integer products).
void matvec_acc(NttPoly* acc, const NttPoly* M, std::size_t rows, std::size_t cols, const NttPoly* x) {
    for (std::size_t r = 0; r < rows; r++)
        for (std::size_t j = 0; j < cols; j++) ntt_mul_acc(acc[r], M[r * cols + j], x[j]);
}

NttPoly ntt_small(const uint16_t* a) { IPoly c; for (std::size_t i = 0; i < D; i++) c[i] = a[i]; return bloom::to_ntt_i64(c.data()); }
NttPoly ntt_bits(const Bits& a) { IPoly c; for (std::size_t i = 0; i < D; i++) c[i] = a[i]; return bloom::to_ntt_i64(c.data()); }
PolyP mod_p(const NttPoly& a) {
    __int128 t[D];
    bloom::from_ntt_i128(a, t);
    PolyP r;
    for (std::size_t i = 0; i < D; i++) { const int64_t v = int64_t(t[i] % P); r[i] = uint16_t(v < 0 ? v + P : v); }
    return r;
}
Bits bits_of(uint64_t v) { Bits b; for (std::size_t i = 0; i < D; i++) b[i] = (v >> i) & 1; return b; }

// ---------- coin matrices, coins, H_c, nullifiers, sets ----------

struct CoinMat { std::vector<NttPoly> As, An, Ad, Ar, Ac, Av; }; // 2xNS, 2xNNK, 2xNDELTA, 2xNR, 2xNR, 2x1 over R_p

std::vector<NttPoly> coin_matrix(std::string_view name, std::size_t polys) {
    Bytes in;
    in.lbl("PQSpark/coinmatrix/1").lbl(name);
    Xof x(in);
    std::vector<NttPoly> m(polys);
    for (auto& f : m) { uint16_t c[D]; for (auto& v : c) v = uint16_t(x.uniform(P)); f = ntt_small(c); }
    return m;
}
const CoinMat& coin_mat() {
    static const CoinMat m{coin_matrix("A_s", 2 * NS), coin_matrix("A_n", 2 * NNK), coin_matrix("A_delta", 2 * NDELTA),
                           coin_matrix("A_r", 2 * NR), coin_matrix("A_c", 2 * NR), coin_matrix("A_v", 2)};
    return m;
}

template <std::size_t n> std::array<NttPoly, n> ntt_bits(const std::array<Bits, n>& v) {
    std::array<NttPoly, n> out;
    for (std::size_t i = 0; i < n; i++) out[i] = ntt_bits(v[i]);
    return out;
}

std::array<PolyP, 2> commit_value(const std::array<Bits, NR>& r, uint64_t v) { // C = A_c r + A_v bits(v)
    const CoinMat& M = coin_mat();
    const auto rh = ntt_bits(r);
    const NttPoly bh = ntt_bits(bits_of(v));
    NttPoly acc[2] = {};
    matvec_acc(acc, M.Ac.data(), 2, NR, rh.data());
    matvec_acc(acc, M.Av.data(), 2, 1, &bh);
    return {mod_p(acc[0]), mod_p(acc[1])};
}

// (g * nf + sum_t w_t e_t)_iota = (<c, nk> mod p)_iota with 0 <= sum_t w_t e_t < g.
void nullifier_parts(const uint16_t* c /* 8 * D */, const std::array<Bits, 8>& nk, Nullifier& nf, std::array<Bits, 11>* e) {
    const auto nh = ntt_bits(nk);
    NttPoly acc{};
    for (std::size_t t = 0; t < 8; t++) ntt_mul_acc(acc, ntt_small(c + t * D), nh[t]);
    const PolyP y = mod_p(acc);
    for (std::size_t i = 0; i < D; i++) {
        nf[i] = uint8_t(y[i] / G_NF);
        uint32_t rem = y[i] % G_NF; // the top value p - 1 lands in bucket 42 with remainder 0
        if (!e) continue;
        const bool top = rem > 1023;
        if (top) rem -= WE[10];
        for (std::size_t t = 0; t < 10; t++) (*e)[t][i] = (rem >> t) & 1;
        (*e)[10][i] = top;
    }
}

Bytes enc_nf(const Nullifier& nf) { // 6 bits per coefficient, least significant first: 48 bytes
    Bytes out;
    out.resize(48, 0);
    for (std::size_t i = 0; i < D; i++)
        for (int b = 0; b < 6; b++) out[(6 * i + b) / 8] |= uint8_t(((nf[i] >> b) & 1) << ((6 * i + b) % 8));
    return out;
}

} // namespace

Coin make_coin(const SpendKey& key, const CoinSecret& cs) {
    const CoinMat& M = coin_mat();
    const auto sh = ntt_bits(key.s);
    const auto nh = ntt_bits(key.nk);
    const auto dh = ntt_bits(cs.delta);
    const auto rh = ntt_bits(cs.r);
    NttPoly acc[2] = {};
    matvec_acc(acc, M.As.data(), 2, NS, sh.data());
    matvec_acc(acc, M.An.data(), 2, NNK, nh.data());
    matvec_acc(acc, M.Ad.data(), 2, NDELTA, dh.data());
    matvec_acc(acc, M.Ar.data(), 2, NR, rh.data());
    return Coin{{mod_p(acc[0]), mod_p(acc[1])}, commit_value(cs.r, cs.v)};
}

std::array<PolyP, 8> hash_c(const Coin& coin) {
    Bytes in;
    in.lbl("PQSpark/Hc/1").polyp(coin.P[0]).polyp(coin.P[1]).polyp(coin.C[0]).polyp(coin.C[1]);
    Xof x(in);
    std::array<PolyP, 8> c;
    for (auto& f : c) for (auto& v : f) v = uint16_t(x.uniform(P));
    return c;
}

Nullifier nullifier(const std::array<PolyP, 8>& c, const std::array<Bits, 8>& nk) {
    Nullifier nf;
    nullifier_parts(c[0].data(), nk, nf, nullptr);
    return nf;
}

Hash detail::set_digest_of(uint32_t group, std::span<const Coin> coins) {
    Bytes in;
    in.lbl("PQSpark/set/1").u32(group);
    Hash d = shake256_32(in);
    for (const Coin& c : coins) {
        Bytes b;
        b.lbl("PQSpark/set/1").raw(d).polyp(c.P[0]).polyp(c.P[1]).polyp(c.C[0]).polyp(c.C[1]);
        d = shake256_32(b);
    }
    return d;
}

AnonSet build_set(uint32_t group, std::span<const Coin> coins) {
    if (coins.empty() || coins.size() > N) throw std::invalid_argument("a set holds 1 to N coins");
    static_assert(sizeof(std::array<PolyP, 8>) == 8 * D * sizeof(uint16_t));
    AnonSet s;
    s.cols.resize(N * COL * D);
    for (std::size_t j = 0; j < coins.size(); j++) {
        uint16_t* col = &s.cols[j * COL * D];
        std::memcpy(col, coins[j].P[0].data(), 2 * D);
        std::memcpy(col + D, coins[j].P[1].data(), 2 * D);
        std::memcpy(col + 2 * D, coins[j].C[0].data(), 2 * D);
        std::memcpy(col + 3 * D, coins[j].C[1].data(), 2 * D);
        const auto c = hash_c(coins[j]);
        std::memcpy(col + 4 * D, c.data(), 8 * D * sizeof(uint16_t));
    }
    for (std::size_t j = coins.size(); j < N; j++) // padding: column j repeats column j mod m
        std::memcpy(&s.cols[j * COL * D], &s.cols[(j % coins.size()) * COL * D], COL * D * sizeof(uint16_t));
    s.digest = detail::set_digest_of(group, coins);
    return s;
}

namespace {

// ---------- shapes and commitment keys ----------

constexpr std::size_t IN_W = NDELTA + NR + 1 + 11; // per input before u_1..u_K, v: delta, r, b, e

struct Shape {
    std::size_t n, m, beta, m1, ncm, m2, m2a, rows;
    Rq R;
    ShapeRow P;
    gauss::Param g1, gb, g2, ge; // the prover's Gaussians, sigma^2 as exact rationals (spec: gamma^2 eta^2 alpha^2, ...)
    // Ajtai vector s1 = (s, nk, per input (delta, r, b, e, u_1..u_K, v), per output (b, r), carries), then the sign.
    std::size_t s() const { return 0; }
    std::size_t nk() const { return NS; }
    std::size_t in(std::size_t i) const { return (n ? NS + NNK : 0) + (IN_W + K + 1) * i; } // no key part without inputs
    std::size_t in_delta(std::size_t i) const { return in(i); }
    std::size_t in_r(std::size_t i) const { return in(i) + NDELTA; }
    std::size_t in_b(std::size_t i) const { return in(i) + NDELTA + NR; }
    std::size_t in_e(std::size_t i) const { return in(i) + NDELTA + NR + 1; }
    std::size_t in_u(std::size_t i, std::size_t j) const { return in(i) + IN_W + j; } // j = 0..K-1, then v at j = K
    std::size_t out(std::size_t o) const { return in(n) + (1 + NR) * o; }
    std::size_t out_b(std::size_t o) const { return out(o); }
    std::size_t out_r(std::size_t o) const { return out(o) + 1; }
    std::size_t car() const { return out(m); }
    std::size_t bb() const { return m1; }
    // BDLOP message rows, then the row of the quadratic garbage.
    std::size_t row_c(std::size_t i, std::size_t t) const { return 8 * i + t; }
    std::size_t row_w(std::size_t i, std::size_t j) const { return 8 * n + j * n + i; } // level j + 1
    std::size_t row_y(std::size_t t) const { return (8 + K) * n + t; }
    std::size_t row_g(std::size_t j) const { return (8 + K) * n + NY + j; }
    std::size_t row_t() const { return (8 + K) * n + NY + NG; }
};

Shape make_shape(std::size_t n, std::size_t m) {
    if (n > MAX_IN || m < 1 || m > MAX_OUT) throw std::invalid_argument("0 to 8 inputs and 1 to 16 outputs");
    const ShapeRow& sr = SHAPES[n][m - 1];
    if (sr.len == 0) throw std::invalid_argument("8-input transactions take at most 15 outputs");
    Shape S;
    S.n = n;
    S.m = m;
    S.beta = std::size_t(std::bit_width(2 * (std::max(n, m) + 1) - 1)); // ceil(log2(2 (max(n, m) + 1)))
    S.m1 = S.car() + S.beta;
    S.P = sr;
    S.ncm = sr.ncm;
    S.m2 = sr.m2;
    S.m2a = S.m2 - S.ncm; // A2 = [A2' | I]; the BDLOP rows act on the first m2a coordinates only
    S.rows = S.row_t() + 1;
    S.R = make_rq(sr.lvl);
    const uint64_t alpha2 = (S.m1 - (K + 1) * n) * D + (K + 1) * n; // alpha^2, bound on ||s1||^2
    // sigma_1 = 1.2 * 140 * alpha, sigma_b = 1.2 * 8 * sqrt(d), sigma_2 = 1.2 * 140 * sqrt(m2 d), sigma_e = sqrt(337) alpha
    // (tools/gen_pqspark_shapes.py); 1.2^2 * 140^2 = 28224 and 1.2^2 * 8^2 * 64 = 147456/25.
    static_assert(D == 64 && ETA == 140 && KAPPA == 8 && GAMMA1 == 1.2 && GAMMAB == 1.2 && GAMMA2 == 1.2 && GAMMAE == 1.0);
    S.g1 = gauss::make_param(28224 * alpha2, 1);
    S.gb = gauss::make_param(147456, 25);
    S.g2 = gauss::make_param(28224 * S.m2 * D, 1);
    S.ge = gauss::make_param(337 * alpha2, 1);
    return S;
}

struct Keys {
    Shape S;
    std::vector<NttPoly> A1, A2, B; // ncm x (m1 + 1), ncm x m2a, rows x m2a over R_q
};

std::vector<NttPoly> key_matrix(const Shape& S, std::string_view label, std::size_t polys) {
    Bytes in;
    in.lbl("PQSpark/matrix").u16(PROOF_VERSION).u16(PARAM_SET).lbl(label).u8(S.n).u8(S.m).u64(S.R.q);
    Xof x(in);
    std::vector<NttPoly> M(polys);
    for (auto& f : M) { Poly c; for (auto& v : c) v = x.uniform(S.R.q); f = S.R.ntt(c); }
    return M;
}

const Keys& keys_for(std::size_t n, std::size_t m) {
    static std::mutex mu;
    static std::map<std::pair<std::size_t, std::size_t>, std::unique_ptr<Keys>> cache;
    std::lock_guard<std::mutex> lock(mu);
    auto& slot = cache[{n, m}];
    if (!slot) {
        const Shape S = make_shape(n, m);
        slot.reset(new Keys{S, key_matrix(S, "A1", S.ncm * (S.m1 + 1)), key_matrix(S, "A2", S.ncm * S.m2a),
                            key_matrix(S, "B", S.rows * S.m2a)});
    }
    return *slot;
}

// ---------- Fiat-Shamir ----------

struct Transcript {
    Bytes xenc;
    std::vector<Bytes> msgs;
    Xof round(uint8_t r) const { // SHAKE256(lbl ‖ u8 r ‖ enc(x_tx) ‖ M_1 ‖ ... ‖ M_r), each M length-prefixed
        Bytes in;
        in.lbl("PQSpark/fs/1").u8(r).raw(xenc);
        for (std::size_t i = 0; i < r; i++) in.u32(msgs.at(i).size()).raw(msgs[i]);
        return Xof(in);
    }
};

// Exact test ||c^64||_1 <= 140^64 in Z[X]/(X^64 + 1): three squarings in 128-bit integers (coefficients of c^8
// are below ||c||_1^8 < 2^72), three more in sign-magnitude multi-limb integers (c^64 below 2^574).
// ponytail: plain schoolbook, about 0.5 M limb products; sigma-symmetry would halve it if it ever matters.
constexpr std::size_t NL = 10;
struct Big { uint64_t w[NL] = {}; };
void big_muladd(Big& acc, const Big& a, const Big& b, std::size_t la) {
    for (std::size_t i = 0; i < la; i++) {
        if (!a.w[i]) continue;
        unsigned __int128 carry = 0;
        std::size_t k = i;
        for (std::size_t j = 0; j < la && k < NL; j++, k++) {
            const unsigned __int128 t = (unsigned __int128)a.w[i] * b.w[j] + acc.w[k] + carry;
            acc.w[k] = uint64_t(t);
            carry = t >> 64;
        }
        for (; carry && k < NL; k++) { const unsigned __int128 t = (unsigned __int128)acc.w[k] + carry; acc.w[k] = uint64_t(t); carry = t >> 64; }
    }
}
int big_cmp(const Big& a, const Big& b) {
    for (std::size_t i = NL; i-- > 0;) if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
    return 0;
}
Big big_sub(const Big& a, const Big& b) { // a >= b
    Big r;
    unsigned __int128 borrow = 0;
    for (std::size_t i = 0; i < NL; i++) {
        const unsigned __int128 t = (unsigned __int128)a.w[i] - b.w[i] - borrow;
        r.w[i] = uint64_t(t);
        borrow = (t >> 64) & 1;
    }
    return r;
}
void big_add(Big& a, const Big& b) {
    unsigned __int128 carry = 0;
    for (std::size_t i = 0; i < NL; i++) { const unsigned __int128 t = (unsigned __int128)a.w[i] + b.w[i] + carry; a.w[i] = uint64_t(t); carry = t >> 64; }
}

bool in_challenge_set(const std::array<int8_t, D>& c) {
    __int128 y[D];
    for (std::size_t i = 0; i < D; i++) y[i] = c[i];
    for (int sq = 0; sq < 3; sq++) {
        __int128 w[D] = {};
        for (std::size_t i = 0; i < D; i++)
            for (std::size_t j = 0; j < D; j++) { if (i + j < D) w[i + j] += y[i] * y[j]; else w[i + j - D] -= y[i] * y[j]; }
        std::memcpy(y, w, sizeof y);
    }
    Big mag[D];
    bool neg[D];
    for (std::size_t i = 0; i < D; i++) {
        neg[i] = y[i] < 0;
        const unsigned __int128 a = neg[i] ? (unsigned __int128)(-y[i]) : (unsigned __int128)y[i];
        mag[i].w[0] = uint64_t(a);
        mag[i].w[1] = uint64_t(a >> 64);
    }
    const std::size_t limbs[3] = {2, 3, 5}; // limbs of c^8, c^16, c^32
    for (int sq = 0; sq < 3; sq++) {
        Big pos[D], ng[D];
        for (std::size_t i = 0; i < D; i++)
            for (std::size_t j = 0; j < D; j++) {
                const bool wrap = i + j >= D;
                const std::size_t k = wrap ? i + j - D : i + j;
                big_muladd((neg[i] != neg[j]) != wrap ? ng[k] : pos[k], mag[i], mag[j], limbs[sq]);
            }
        for (std::size_t k = 0; k < D; k++) {
            neg[k] = big_cmp(pos[k], ng[k]) < 0;
            mag[k] = neg[k] ? big_sub(ng[k], pos[k]) : big_sub(pos[k], ng[k]);
        }
    }
    Big l1, bound, tmp;
    for (std::size_t k = 0; k < D; k++) big_add(l1, mag[k]);
    bound.w[0] = 1;
    Big eta;
    eta.w[0] = uint64_t(ETA);
    for (int i = 0; i < 64; i++) { tmp = Big{}; big_muladd(tmp, bound, eta, NL - 1); bound = tmp; }
    return big_cmp(l1, bound) <= 0;
}

// Uniform over C = {c : coefficients in [-8, 8], sigma(c) = c, ||c^64||_1 <= 140^64}.
std::array<int8_t, D> challenge_c(Xof& x) {
    for (;;) {
        std::array<int8_t, D> c{};
        for (std::size_t i = 0; i < D / 2; i++) {
            uint8_t b;
            do b = x.byte(); while (b == 255);
            c[i] = int8_t(int(b % 17) - KAPPA);
        }
        for (std::size_t i = 1; i < D / 2; i++) c[D - i] = int8_t(-c[i]);
        if (in_challenge_set(c)) return c;
    }
}

// ---------- bit-level encoding: fixed-width words and Golomb-Rice for Gaussian coefficients ----------

struct BitWriter {
    Bytes out;
    std::size_t nbits = 0;
    void bit(unsigned b) {
        if (nbits % 8 == 0) out.push_back(0);
        out.back() |= uint8_t(b << (nbits % 8));
        nbits++;
    }
    void bits(uint64_t v, int n) { for (int i = 0; i < n; i++) bit((v >> i) & 1); }
    bool over = false; // a value did not fit its code (the prover restarts)
    void rice(int64_t v, int k) {
        const uint64_t a = uint64_t(v < 0 ? -v : v);
        if ((a >> k) > RICE_CAP) { over = true; return; }
        for (uint64_t q = a >> k; q; q--) bit(1);
        bit(0);
        bits(a, k);
        if (a) bit(v < 0);
    }
    void polys(const std::vector<Poly>& v, int w) { for (auto& p : v) for (auto c : p) bits(c, w); }
    void rice_vec(const std::vector<int64_t>& v, int k) { for (auto x : v) rice(x, k); }
};

struct BitReader {
    std::span<const uint8_t> in;
    std::size_t pos = 0;
    bool ok = true;
    unsigned bit() {
        if (pos >= in.size() * 8) { ok = false; return 0; }
        const unsigned b = (in[pos / 8] >> (pos % 8)) & 1;
        pos++;
        return b;
    }
    uint64_t bits(int n) { uint64_t v = 0; for (int i = 0; i < n; i++) v |= uint64_t(bit()) << i; return v; }
    int64_t rice(int k) {
        uint64_t q = 0;
        while (ok && bit()) if (++q > RICE_CAP) { ok = false; return 0; }
        const int64_t a = int64_t((q << k) | bits(k));
        return a && bit() ? -a : a;
    }
    std::vector<Poly> polys(std::size_t n, int w, uint64_t q) {
        std::vector<Poly> v(n);
        for (auto& p : v) for (auto& c : p) { c = bits(w); if (c >= q) ok = false; }
        return v;
    }
    std::vector<int64_t> rice_vec(std::size_t n, int k) { std::vector<int64_t> v(n); for (auto& x : v) x = rice(k); return v; }
    // End of a message: padding bits up to the byte boundary must be zero. Returns the message's bytes.
    Bytes end_msg(std::size_t& from) {
        while (pos % 8) if (bit()) ok = false;
        Bytes b;
        if (ok) b.raw(in.subspan(from, pos / 8 - from));
        from = pos / 8;
        return b;
    }
};

using u128 = unsigned __int128;
u128 norm2(const std::vector<int64_t>& v) { u128 s = 0; for (auto x : v) s += u128(uint64_t(x < 0 ? -x : x)) * uint64_t(x < 0 ? -x : x); return s; }
// A message of fixed-width polynomials. A message's bytes in the proof are the bytes Fiat-Shamir hashes.
Bytes pack(const std::vector<Poly>& v, int w) { BitWriter bw; bw.polys(v, w); return std::move(bw.out); }

// ---------- commitment compression (LNP22 App. A, Fig. 17) ----------

uint64_t power2round(uint64_t r, int Dd) { return (r + (uint64_t(1) << (Dd - 1)) - 1) >> Dd; } // r = r1 2^D + r0, r0 in (-2^(D-1), 2^(D-1)]
struct Dec { uint64_t hi; int64_t lo; };
Dec decompose(uint64_t r, uint64_t q, uint64_t g) { // r = hi g + lo, lo in (-g/2, g/2], hi in [0, (q-1)/g)
    int64_t lo = int64_t(r % g);
    if (uint64_t(lo) > g / 2) lo -= int64_t(g);
    if (r - uint64_t(lo) == q - 1) return {0, lo - 1}; // the top cell wraps to 0
    return {(r - uint64_t(lo)) / g, lo};
}

// ---------- the statement set S_tx after batching ----------

// One Type-2 batching row: G = Q2 + c * L1 + c^2 * K0, homogeneous of degree 2 in (x, c), whose constant
// coefficient vanishes on a valid witness. A coefficient equation <gamma, x> = 0 enters as the polynomial
// sigma(gamma) x (its constant coefficient is the inner product): G must stay linear over the sigma-invariant
// challenges c, so the equations cannot be collapsed to scalars. Public polynomials are kept in the NTT domain.
struct Row {
    uint64_t gb = 0;               // binary, signed form: sum <y', y' - b 1> = 0                      (S2)
    NttPoly sgbb;                  // sign constancy: coefficients 1..63 of the sign coordinate vanish  (S1)
    std::vector<NttPoly> sgd;      // n * K: selector coefficients >= d~ vanish                         (S3)
    std::vector<uint64_t> gc;      // n * (K + 1): selector sums equal b                                (S3)
    std::vector<NttPoly> srho, sgy;// range proof: sigma(R^T gamma) (m1) and sigma(gamma) (NY)
    uint64_t k0 = 0;               // <gamma, z_e>
    std::vector<NttPoly> sge;      // n * 11: remainder bits vanish where nf = K                        (S6)
    std::vector<char> has_ge;      // n: whether input i has a coefficient in the top bucket
    std::vector<NttPoly> sgcar;    // beta: coefficient 63 of every carry vanishes                      (S8)
    std::vector<NttPoly> pi1, spsi, pis, spsis; // membership: n, n * COL, n * (K - 1), n * (K - 1)     (S4)
    std::vector<NttPoly> stau, sgk;// last level: sigma(T_K^T gamma) and sigma(gamma), times q2
};

struct Ctx {
    const Keys& key;
    const Shape& S;
    const Rq& R;
    const TxStatement& st;
    std::size_t n, m;
    std::vector<int8_t> Rm;                 // RP x (m1 * D) range-proof challenge, entries in {-1, 0, 1}
    std::vector<std::vector<uint16_t>> phi; // level challenges mod p: L x (COL * D), then L x D
    std::vector<const AnonSet*> uniq;       // distinct sets; inputs on one set share its fold
    std::vector<std::size_t> set_of;
    std::vector<std::vector<uint16_t>> Tk;  // last folded matrix per distinct set: D columns of length D
    std::vector<Row> rows;
    std::vector<NttPoly> mu;                // Type-1 batching
    std::vector<Poly> h;                    // garbage openings
    std::vector<int64_t> ze;
    std::vector<Poly> nfK;                  // per input: q2 * g * nf
    std::vector<NttPoly> couth;             // per output, 2 rows: C^out
    Poly fpoly{}, ones63{};

    Ctx(const Keys& k, const TxStatement& st_) : key(k), S(k.S), R(k.S.R), st(st_), n(k.S.n), m(k.S.m) {
        for (std::size_t i = 0; i < n; i++) {
            std::size_t u = 0;
            while (u < uniq.size() && uniq[u] != st.sets[i]) u++;
            if (u == uniq.size()) uniq.push_back(st.sets[i]);
            set_of.push_back(u);
            Poly f;
            for (std::size_t t = 0; t < D; t++) f[t] = R.mul(R.q2, uint64_t(G_NF) * st.nfs[i][t]);
            nfK.push_back(f);
        }
        for (auto& o : st.outs) for (auto& row : o) couth.push_back(ntt_small(row.data()));
        for (std::size_t t = 0; t < D; t++) {
            const uint64_t bit = (st.a_abs >> t) & 1;
            fpoly[t] = bit ? (st.a_negative ? R.q - 1 : 1) : 0;
            ones63[t] = t < D - 1;
        }
    }
    uint64_t lift(uint64_t v) const { return R.mul(v, R.q2); }
    Poly lift_poly(const uint16_t* v) const { Poly p; for (std::size_t t = 0; t < D; t++) p[t] = lift(v[t]); return p; }

    std::vector<uint16_t> draw_phi(const Transcript& tr, std::size_t level) { // level 1..K
        Xof x = tr.round(uint8_t(level));
        std::vector<uint16_t> v(L * (level == 1 ? COL * D : D));
        for (auto& c : v) c = uint16_t(x.uniform(R.q) % P); // U_q reduced mod p is uniform mod p (q = p q2)
        return v;
    }

    void draw_R(const Transcript& tr) {
        Xof x = tr.round(K + 1);
        Rm.resize(RP * S.m1 * D);
        std::vector<uint8_t> buf((Rm.size() + 3) / 4);
        x.take(buf.data(), buf.size());
        for (std::size_t i = 0; i < Rm.size(); i++) { // Bin_1: b0 - b1, bits least significant first
            const unsigned two = buf[i / 4] >> (2 * (i % 4));
            Rm[i] = int8_t(int(two & 1) - int((two >> 1) & 1));
        }
    }

    void draw_gamma(const Transcript& tr) {
        Xof x = tr.round(K + 2);
        auto u = [&] { return x.uniform(R.q); };
        auto up = [&] { return uint16_t(u() % P); };
        const std::size_t rc = S.m1 * D;
        rows.assign(LAMBDA, Row{});
        for (auto& r : rows) {
            r.gb = u();
            auto spoly = [&](const Poly& g) { return R.ntt(R.sigma(g)); };
            {
                Poly g{};
                for (std::size_t t = 1; t < D; t++) g[t] = u();
                r.sgbb = spoly(g);
            }
            r.gc.resize(n * (K + 1));
            for (std::size_t i = 0; i < n; i++) {
                for (std::size_t j = 0; j < K; j++) {
                    Poly g{};
                    for (std::size_t t = DT; t < D; t++) g[t] = u();
                    r.sgd.push_back(spoly(g));
                }
                for (std::size_t j = 0; j <= K; j++) r.gc[i * (K + 1) + j] = u();
            }
            std::vector<uint64_t> gf(RP);
            for (auto& v : gf) v = u();
            // rho = R^T gamma. Gamma is split into 13-bit limbs so int32 sums (< 2^21) vectorise.
            // ponytail: 3 * RP * m1 * D multiply-adds per row; R's entries are in {-1, 0, 1}, so subset-sum
            // tables over 8 rows at a time would be several times faster if this phase matters.
            std::vector<int32_t> acc(3 * rc, 0);
            for (std::size_t j = 0; j < RP; j++) {
                const int8_t* row = &Rm[j * rc];
                for (int lb = 0; lb < 3; lb++) {
                    const int32_t g = int32_t((gf[j] >> (13 * lb)) & 0x1fff);
                    int32_t* a = &acc[std::size_t(lb) * rc];
                    for (std::size_t c = 0; c < rc; c++) a[c] += row[c] * g;
                }
            }
            for (std::size_t i = 0; i < S.m1; i++) {
                Poly rho;
                for (std::size_t t = 0; t < D; t++) {
                    const std::size_t c = i * D + t;
                    rho[t] = R.from_i(int64_t(acc[c]) + (int64_t(acc[rc + c]) << 13) + (int64_t(acc[2 * rc + c]) << 26));
                }
                r.srho.push_back(spoly(rho));
            }
            for (std::size_t t = 0; t < NY; t++) {
                Poly g;
                std::copy_n(&gf[t * D], D, g.begin());
                r.sgy.push_back(spoly(g));
            }
            unsigned __int128 k0 = 0;
            for (std::size_t j = 0; j < RP; j++) k0 += (unsigned __int128)gf[j] * R.from_i(ze[j]);
            r.k0 = uint64_t(k0 % R.q);
            for (std::size_t i = 0; i < n; i++) {
                bool any = false;
                for (std::size_t t = 0; t < 11; t++) {
                    Poly g{};
                    for (std::size_t c = 0; c < D; c++) if (st.nfs[i][c] == K_NF) { g[c] = u(); any = true; }
                    r.sge.push_back(any ? spoly(g) : NttPoly{});
                }
                r.has_ge.push_back(any);
            }
            for (std::size_t c = 0; c < S.beta; c++) {
                Poly g{};
                g[D - 1] = u();
                r.sgcar.push_back(spoly(g));
            }

            // Membership (S4). Every check holds mod p, so its weights are reduced mod p and the statement is
            // multiplied by q2 to make it a relation mod q.
            for (std::size_t i = 0; i < n; i++) {
                uint16_t g1[L];
                for (auto& c : g1) c = up();
                Poly pi{};
                for (std::size_t l = 0; l < L; l++) pi[DT * l] = lift(g1[l]);
                r.pi1.push_back(R.ntt(pi));
                std::vector<uint16_t> psi(COL * D);
                for (std::size_t e = 0; e < COL * D; e++) {
                    uint64_t a = 0;
                    for (std::size_t l = 0; l < L; l++) a += uint64_t(g1[l]) * phi[0][l * COL * D + e];
                    psi[e] = uint16_t(a % P);
                }
                for (std::size_t c = 0; c < COL; c++) r.spsi.push_back(R.ntt(R.sigma(lift_poly(&psi[c * D]))));
                for (std::size_t lv = 0; lv + 1 < K; lv++) {
                    uint16_t gl[L], ps[D];
                    for (auto& c : gl) c = up();
                    Poly pl{};
                    for (std::size_t l = 0; l < L; l++) pl[DT * l] = lift(gl[l]);
                    for (std::size_t t = 0; t < D; t++) {
                        uint64_t a = 0;
                        for (std::size_t l = 0; l < L; l++) a += uint64_t(gl[l]) * phi[lv + 1][l * D + t];
                        ps[t] = uint16_t(a % P);
                    }
                    r.pis.push_back(R.ntt(pl));
                    r.spsis.push_back(R.ntt(R.sigma(lift_poly(ps))));
                }
                std::vector<uint16_t> gk(D);
                for (auto& c : gk) c = up();
                r.stau.push_back(spoly(lift_poly(bloom::fold(gk, 1, Tk[set_of[i]], D).data())));
                r.sgk.push_back(spoly(lift_poly(gk.data())));
            }
        }
    }

    std::size_t n_mu() const { return 2 + n + 2 * m + NG; }
    void draw_mu(const Transcript& tr) {
        Xof x = tr.round(K + 3);
        mu.resize(n_mu());
        for (auto& f : mu) { Poly c; for (auto& v : c) v = x.uniform(R.q); f = R.ntt(c); }
    }

    // Per garbage polynomial j: H_j = Tr(G_2j) + X^{d/2} Tr(G_2j+1), split into its Q2 and L1 parts.
    // x1: m1 + 1 Ajtai polynomials (sign last); xm: BDLOP message rows; X, XM: their NTTs.
    void hparts(const std::vector<Poly>& x1, const std::vector<Poly>& xm, const std::vector<NttPoly>& X,
                const std::vector<NttPoly>& XM, std::vector<Poly>& HQ2, std::vector<Poly>& HL1) const {
        const CoinMat& M = coin_mat();
        const Poly& bb = x1[S.bb()];
        const Poly bbones = R.mul_ones(bb);
        NttPoly acc{};
        for (std::size_t i = 0; i < S.m1; i++) ntt_mul_acc(acc, R.ntt(R.sigma(x1[i])), R.ntt(R.psub(x1[i], bbones)));
        const Poly pbin = R.intt(acc);

        // Coin(x_i') for every input, reduced mod q and transformed again; u' sigma(w') per input and level.
        std::vector<NttPoly> coin(4 * n), UW(n * K);
        NttPoly keypart[2] = {};
        if (n) {
            matvec_acc(keypart, M.As.data(), 2, NS, &X[S.s()]);
            matvec_acc(keypart, M.An.data(), 2, NNK, &X[S.nk()]);
        }
        for (std::size_t i = 0; i < n; i++) {
            NttPoly c4[4] = {keypart[0], keypart[1], NttPoly{}, NttPoly{}};
            matvec_acc(c4, M.Ad.data(), 2, NDELTA, &X[S.in_delta(i)]);
            matvec_acc(c4, M.Ar.data(), 2, NR, &X[S.in_r(i)]);
            matvec_acc(c4 + 2, M.Ac.data(), 2, NR, &X[S.in_r(i)]);
            matvec_acc(c4 + 2, M.Av.data(), 2, 1, &X[S.in_b(i)]);
            for (std::size_t c = 0; c < 4; c++) coin[4 * i + c] = R.ntt(R.intt(c4[c]));
            for (std::size_t j = 0; j < K; j++) {
                NttPoly t{};
                ntt_mul_acc(t, X[S.in_u(i, j)], R.ntt(R.sigma(xm[S.row_w(i, j)])));
                UW[i * K + j] = R.ntt(R.intt(t));
            }
        }

        // sigma(1) u' - b for every selector: its constant coefficient is (sum of u') - b.
        std::vector<Poly> psel(n * (K + 1));
        for (std::size_t i = 0; i < n; i++)
            for (std::size_t j = 0; j <= K; j++) psel[i * (K + 1) + j] = R.psub(R.sigma(R.mul_ones(R.sigma(x1[S.in_u(i, j)]))), bb);

        std::vector<Poly> G2(LAMBDA), G1(LAMBDA);
        for (std::size_t r = 0; r < LAMBDA; r++) {
            const Row& W = rows[r];
            NttPoly aq{}, ab{}, al{}, an{}; // quadratic, quadratic-times-b, linear, negated linear
            ntt_mul_acc(al, W.sgbb, X[S.bb()]);
            for (std::size_t i = 0; i < n; i++) {
                ntt_mul_acc(aq, W.pi1[i], UW[i * K]);
                for (std::size_t c = 0; c < 4; c++) ntt_mul_acc(ab, W.spsi[i * COL + c], coin[4 * i + c]);
                for (std::size_t t = 0; t < 8; t++) ntt_mul_acc(ab, W.spsi[i * COL + 4 + t], XM[S.row_c(i, t)]);
                for (std::size_t lv = 0; lv + 1 < K; lv++) {
                    ntt_mul_acc(aq, W.pis[i * (K - 1) + lv], UW[i * K + lv + 1]);
                    ntt_mul_acc(ab, W.spsis[i * (K - 1) + lv], XM[S.row_w(i, lv)]);
                }
                for (std::size_t j = 0; j < K; j++) ntt_mul_acc(al, W.sgd[i * K + j], X[S.in_u(i, j)]);
                ntt_mul_acc(al, W.stau[i], X[S.in_u(i, K)]);
                ntt_mul_acc(an, W.sgk[i], XM[S.row_w(i, K - 1)]);
                if (W.has_ge[i]) for (std::size_t t = 0; t < 11; t++) ntt_mul_acc(al, W.sge[i * 11 + t], X[S.in_e(i) + t]);
            }
            for (std::size_t i = 0; i < S.m1; i++) ntt_mul_acc(an, W.srho[i], X[i]);
            for (std::size_t t = 0; t < NY; t++) ntt_mul_acc(an, W.sgy[t], XM[S.row_y(t)]);
            for (std::size_t c = 0; c < S.beta; c++) ntt_mul_acc(al, W.sgcar[c], X[S.car() + c]);
            Poly l1 = R.psub(R.intt(al), R.intt(an));
            for (std::size_t i = 0; i < psel.size(); i++) l1 = R.padd(l1, R.pscale(psel[i], W.gc[i]));
            Poly q2 = R.pscale(pbin, W.gb);
            if (n) {
                NttPoly t{};
                ntt_mul_acc(t, X[S.bb()], R.ntt(R.intt(ab)));
                q2 = R.padd(q2, R.psub(R.intt(aq), R.intt(t)));
            }
            G2[r] = q2;
            G1[r] = l1;
        }
        HQ2.assign(NG, Poly{});
        HL1.assign(NG, Poly{});
        for (std::size_t j = 0; j < NG; j++) {
            HQ2[j] = R.padd(R.tr(G2[2 * j]), R.mul_xk(R.tr(G2[2 * j + 1]), D / 2));
            HL1[j] = R.padd(R.tr(G1[2 * j]), R.mul_xk(R.tr(G1[2 * j + 1]), D / 2));
        }
    }

    Poly hk0(std::size_t j) const { Poly p{}; p[0] = rows[2 * j].k0; p[D / 2] = rows[2 * j + 1].k0; return p; }

    // The batched quadratic relation, homogenised: F(c s + y, c) = c^2 f(s) + c g1 + g0 with f(s) = 0 on a witness.
    // Type-1 statements: b^2 = 1; (S5) nullifier per input; (S7) both rows of every output; (S8) balance;
    // and per garbage polynomial c g_j + H_j - c^2 h_j.
    Poly F(const std::vector<Poly>& x1, const std::vector<Poly>& xm, const Poly& c) const {
        const CoinMat& M = coin_mat();
        std::vector<NttPoly> X(x1.size()), XM(S.row_g(0));
        for (std::size_t i = 0; i < x1.size(); i++) X[i] = R.ntt(x1[i]);
        for (std::size_t i = 0; i < XM.size(); i++) XM[i] = R.ntt(xm[i]);
        std::vector<Poly> HQ2, HL1;
        hparts(x1, xm, X, XM, HQ2, HL1);
        const Poly& bb = x1[S.bb()];
        const NttPoly& BB = X[S.bb()];
        NttPoly fq{}, fl{}, fk{};
        std::size_t k = 0;
        { // b^2 - c^2
            NttPoly t{};
            ntt_mul_acc(t, BB, BB);
            ntt_mul_acc(fq, mu[k], R.ntt(R.intt(t)));
            ntt_mul_acc(fk, mu[k], R.ntt(R.constant(R.q - 1)));
            k++;
        }
        for (std::size_t i = 0; i < n; i++, k++) { // q2 (<c*', nk'> - b sum_t w_t e_t' - c^2 g nf)
            NttPoly t{};
            for (std::size_t j = 0; j < 8; j++) ntt_mul_acc(t, XM[S.row_c(i, j)], X[S.nk() + j]);
            Poly esum{};
            for (std::size_t j = 0; j < 11; j++) esum = R.padd(esum, R.pscale(x1[S.in_e(i) + j], WE[j]));
            const Poly q = R.pscale(R.psub(R.intt(t), R.pmul(bb, esum)), R.q2);
            ntt_mul_acc(fq, mu[k], R.ntt(q));
            ntt_mul_acc(fk, mu[k], R.ntt(R.pneg(nfK[i])));
        }
        for (std::size_t o = 0; o < m; o++) { // q2 (A_c r' + A_v b' - b C^out), two rows
            NttPoly t[2] = {};
            matvec_acc(t, M.Ac.data(), 2, NR, &X[S.out_r(o)]);
            matvec_acc(t, M.Av.data(), 2, 1, &X[S.out_b(o)]);
            for (std::size_t r = 0; r < 2; r++, k++) {
                NttPoly bc{};
                ntt_mul_acc(bc, BB, couth[2 * o + r]);
                ntt_mul_acc(fl, mu[k], R.ntt(R.pscale(R.psub(R.intt(t[r]), R.intt(bc)), R.q2)));
            }
        }
        { // sum b_i' - sum b_o' - b f - (X - 2)(sum_i 2^i c_i' - b 2^(beta-1) (1 + ... + X^62))
            Poly lhs = R.pneg(R.pmul(bb, fpoly));
            for (std::size_t i = 0; i < n; i++) lhs = R.padd(lhs, x1[S.in_b(i)]);
            for (std::size_t o = 0; o < m; o++) lhs = R.psub(lhs, x1[S.out_b(o)]);
            Poly cq = R.pneg(R.pscale(R.pmul(bb, ones63), uint64_t(1) << (S.beta - 1)));
            for (std::size_t i = 0; i < S.beta; i++) cq = R.padd(cq, R.pscale(x1[S.car() + i], uint64_t(1) << i));
            lhs = R.psub(lhs, R.psub(R.mul_xk(cq, 1), R.pscale(cq, 2)));
            ntt_mul_acc(fl, mu[k], R.ntt(lhs));
            k++;
        }
        for (std::size_t j = 0; j < NG; j++, k++) {
            ntt_mul_acc(fq, mu[k], R.ntt(HQ2[j]));
            ntt_mul_acc(fl, mu[k], R.ntt(R.padd(xm[S.row_g(j)], HL1[j])));
            ntt_mul_acc(fk, mu[k], R.ntt(R.psub(hk0(j), h[j])));
        }
        return R.padd(R.intt(fq), R.pmul(c, R.padd(R.intt(fl), R.pmul(c, R.intt(fk)))));
    }
};

Bytes enc_statement(const Shape& S, const TxStatement& st) {
    Bytes x;
    x.u16(PROOF_VERSION).u16(PARAM_SET).u8(S.n).u8(S.m).u32(S.R.q2);
    for (std::size_t i = 0; i < S.n; i++) x.raw(st.sets[i]->digest).raw(enc_nf(st.nfs[i]));
    for (auto& o : st.outs) x.polyp(o[0]).polyp(o[1]);
    x.u8(st.a_abs == 0 ? 0 : st.a_negative ? 2 : 1).u64(st.a_abs).raw(st.tx_digest);
    return x;
}

bool statement_ok(const TxStatement& st) {
    if (st.sets.size() != st.nfs.size() || st.sets.size() > MAX_IN || st.outs.empty() || st.outs.size() > MAX_OUT) return false;
    if (st.a_abs == 0 && st.a_negative) return false;
    for (auto* s : st.sets) if (!s || s->cols.size() != N * COL * D) return false;
    for (auto& nf : st.nfs) for (auto c : nf) if (c > K_NF) return false;
    for (auto& o : st.outs) for (auto& row : o) for (auto c : row) if (c >= P) return false;
    return true;
}

std::vector<Poly> polys_of(const Rq& R, const std::vector<int64_t>& v) {
    std::vector<Poly> out(v.size() / D);
    for (std::size_t i = 0; i < v.size(); i++) out[i / D][i % D] = R.from_i(v[i]);
    return out;
}

} // namespace

void warm_keys(std::size_t n_in, std::size_t n_out) { (void)keys_for(n_in, n_out); }

std::array<int8_t, D> detail::fs_challenge_c(uint8_t round, std::span<const uint8_t> x_enc, const std::vector<std::vector<uint8_t>>& msgs) {
    Transcript tr;
    tr.xenc.raw(x_enc);
    for (auto& mm : msgs) { tr.msgs.emplace_back(); tr.msgs.back().raw(mm); }
    Xof x = tr.round(round);
    return challenge_c(x);
}

namespace {

Poly challenge_poly(const Rq& R, const std::array<int8_t, D>& c) {
    Poly p;
    for (std::size_t i = 0; i < D; i++) p[i] = R.from_i(c[i]);
    return p;
}

// t_A-style product: A1 x1 + A2' x2[0..m2a) + x2[m2a..m2), ncm polynomials.
std::vector<Poly> ajtai(const Keys& key, const std::vector<Poly>& x1, const std::vector<Poly>& x2) {
    const Shape& S = key.S;
    std::vector<NttPoly> h1(S.m1 + 1), h2(S.m2a), acc(S.ncm);
    for (std::size_t i = 0; i <= S.m1; i++) h1[i] = S.R.ntt(x1[i]);
    for (std::size_t i = 0; i < S.m2a; i++) h2[i] = S.R.ntt(x2[i]);
    matvec_acc(acc.data(), key.A1.data(), S.ncm, S.m1 + 1, h1.data());
    matvec_acc(acc.data(), key.A2.data(), S.ncm, S.m2a, h2.data());
    std::vector<Poly> out(S.ncm);
    for (std::size_t r = 0; r < S.ncm; r++) out[r] = S.R.padd(S.R.intt(acc[r]), x2[S.m2a + r]);
    return out;
}

std::vector<Poly> bdlop(const Keys& key, const std::vector<Poly>& x2) { // B x2[0..m2a), one polynomial per row
    const Shape& S = key.S;
    std::vector<NttPoly> h2(S.m2a), acc(S.rows);
    for (std::size_t i = 0; i < S.m2a; i++) h2[i] = S.R.ntt(x2[i]);
    matvec_acc(acc.data(), key.B.data(), S.rows, S.m2a, h2.data());
    std::vector<Poly> out(S.rows);
    for (std::size_t r = 0; r < S.rows; r++) out[r] = S.R.intt(acc[r]);
    return out;
}

template <class T> void append(std::vector<T>& a, const std::vector<T>& b) { a.insert(a.end(), b.begin(), b.end()); }

// The proof's fields as parsed. Every field has one valid encoding, and a message's bytes are hashed as they
// stand in the proof (msgs), so there is no second serialisation.
struct Parsed {
    std::vector<Poly> tA1, tc, tw, tye, tg, h, tv;
    std::vector<int64_t> ze, z1m, zb, z21, hint;
    std::array<int8_t, D> c{};
    std::vector<Bytes> msgs;
    Bytes tvb;
};

std::optional<Parsed> parse(const Shape& S, std::span<const uint8_t> proof) {
    const ShapeRow& P = S.P;
    const Rq& R = S.R;
    const int L = R.bits;
    const std::size_t n = S.n;
    if (proof.size() != P.len) return std::nullopt;
    BitReader br{proof};
    Parsed X;
    std::size_t from = 0;
    X.tA1.resize(S.ncm);
    for (auto& p : X.tA1) for (auto& c : p) { c = br.bits(P.t1bits); if (c > power2round(R.q - 1, P.D)) br.ok = false; }
    X.tc = br.polys(8 * n, L, R.q);
    X.msgs.push_back(br.end_msg(from));
    for (std::size_t j = 0; j + 1 < K; j++) { append(X.tw, br.polys(n, L, R.q)); X.msgs.push_back(br.end_msg(from)); }
    append(X.tw, br.polys(n, L, R.q));
    X.tye = br.polys(NY, L, R.q);
    X.msgs.push_back(br.end_msg(from));
    X.ze = br.rice_vec(RP, P.ke);
    X.tg = br.polys(NG, L, R.q);
    X.msgs.push_back(br.end_msg(from));
    X.h.assign(NG, Poly{});
    for (auto& p : X.h) for (std::size_t t = 0; t < D; t++) if (t != 0 && t != D / 2) { p[t] = br.bits(L); if (p[t] >= R.q) br.ok = false; }
    X.msgs.push_back(br.end_msg(from));
    X.tv = br.polys(2, L, R.q);
    X.tvb = br.end_msg(from);
    for (std::size_t i = 0; i < D / 2; i++) { const uint64_t v = br.bits(5); if (v > 2 * KAPPA) br.ok = false; X.c[i] = int8_t(int(v) - KAPPA); }
    for (std::size_t i = 1; i < D / 2; i++) X.c[D - i] = int8_t(-X.c[i]);
    X.z1m = br.rice_vec(S.m1 * D, P.k1);
    X.zb = br.rice_vec(D, P.kb);
    X.z21 = br.rice_vec(S.m2a * D, P.k2);
    X.hint = br.rice_vec(S.ncm * D, P.kh);
    if (!br.ok) return std::nullopt;
    while (br.pos < proof.size() * 8) if (br.bit()) return std::nullopt; // zero padding up to the fixed length
    return X;
}

} // namespace

bool detail::well_formed(std::size_t n_in, std::size_t n_out, std::span<const uint8_t> proof) {
    return n_in <= MAX_IN && n_out >= 1 && n_out <= MAX_OUT && parse(keys_for(n_in, n_out).S, proof).has_value();
}

std::vector<uint8_t> prove(const TxStatement& st, const TxWitness& w, const Hash& rnd, ProveStats* stats) {
    if (!statement_ok(st) || w.ins.size() != st.sets.size() || w.outs.size() != st.outs.size())
        throw std::invalid_argument("statement and witness shapes do not match");
    const std::size_t n = st.sets.size(), m = st.outs.size();
    const Keys& key = keys_for(n, m);
    const Shape& S = key.S;
    const Rq& R = S.R;

    // ---- the unsigned witness s1, and checks that it opens the statement ----
    std::vector<Bits> s1(S.m1, Bits{});
    if (n) {
        std::copy(w.key.s.begin(), w.key.s.end(), s1.begin() + S.s());
        std::copy(w.key.nk.begin(), w.key.nk.end(), s1.begin() + S.nk());
    }
    std::vector<const uint16_t*> col(n);
    std::vector<std::array<std::size_t, K + 1>> sel(n);
    int64_t diff[D] = {}; // sum b_in - sum b_out - f, coefficient by coefficient
    for (std::size_t i = 0; i < n; i++) {
        const auto& in = w.ins[i];
        if (in.index >= N) throw std::invalid_argument("input index out of range");
        col[i] = &st.sets[i]->cols[in.index * COL * D];
        const Coin coin = make_coin(w.key, in.coin);
        if (std::memcmp(col[i], coin.P[0].data(), 2 * D) || std::memcmp(col[i] + D, coin.P[1].data(), 2 * D) ||
            std::memcmp(col[i] + 2 * D, coin.C[0].data(), 2 * D) || std::memcmp(col[i] + 3 * D, coin.C[1].data(), 2 * D))
            throw std::invalid_argument("input does not open the coin at its index");
        std::copy(in.coin.delta.begin(), in.coin.delta.end(), s1.begin() + S.in_delta(i));
        std::copy(in.coin.r.begin(), in.coin.r.end(), s1.begin() + S.in_r(i));
        s1[S.in_b(i)] = bits_of(in.coin.v);
        Nullifier nf;
        std::array<Bits, 11> e;
        nullifier_parts(col[i] + 4 * D, w.key.nk, nf, &e);
        if (nf != st.nfs[i]) throw std::invalid_argument("nullifier does not match");
        std::copy(e.begin(), e.end(), s1.begin() + S.in_e(i));
        // Selectors: index = x_1 (N/8) + x_2 (N/64) + ... + x_K d + x_{K+1}.
        for (std::size_t j = 0; j < K; j++) sel[i][j] = (in.index / (N >> (3 * (j + 1)))) % DT;
        sel[i][K] = in.index % D;
        for (std::size_t j = 0; j <= K; j++) s1[S.in_u(i, j)][sel[i][j]] = 1;
        for (std::size_t t = 0; t < D; t++) diff[t] += (in.coin.v >> t) & 1;
    }
    for (std::size_t o = 0; o < m; o++) {
        if (commit_value(w.outs[o].r, w.outs[o].v) != st.outs[o]) throw std::invalid_argument("output does not open its commitment");
        s1[S.out_b(o)] = bits_of(w.outs[o].v);
        std::copy(w.outs[o].r.begin(), w.outs[o].r.end(), s1.begin() + S.out_r(o));
        for (std::size_t t = 0; t < D; t++) diff[t] -= (w.outs[o].v >> t) & 1;
    }
    for (std::size_t t = 0; t < D; t++) diff[t] -= ((st.a_abs >> t) & 1) * (st.a_negative ? -1 : 1);
    { // carries: diff = (X - 2) Cq with deg Cq <= 62, and Cq + 2^(beta-1) has beta-bit coefficients
        int64_t cq[D] = {}, prev = 0;
        for (std::size_t t = 0; t + 1 < D; t++) {
            const int64_t num = prev - diff[t];
            if (num % 2) throw std::invalid_argument("transaction does not balance");
            cq[t] = prev = num / 2;
        }
        if (prev != diff[D - 1]) throw std::invalid_argument("transaction does not balance");
        for (std::size_t t = 0; t + 1 < D; t++) {
            const int64_t v = cq[t] + (int64_t(1) << (S.beta - 1));
            if (v < 0 || v >= (int64_t(1) << S.beta)) throw std::invalid_argument("transaction does not balance");
            for (std::size_t c = 0; c < S.beta; c++) s1[S.car() + c][t] = (v >> c) & 1;
        }
    }
    uint64_t enorm2 = 0; // ||e||^2 of the range-checked vector (all of s1)
    for (auto& f : s1) for (auto c : f) {
        if (c > 1) throw std::invalid_argument("witness is not binary");
        enorm2 += c;
    }

    Ctx C(key, st);
    Transcript base;
    base.xenc = enc_statement(S, st);
    const ShapeRow& P = S.P;
    const int L = R.bits;
    const uint64_t mh = (R.q - 1) / P.gamma; // number of high parts of w
    // ln M of the two rejection steps, 43/36 and 25/72, are constants in gauss_consts.h (static_assert above on gamma).

    for (unsigned attempt = 1;; attempt++) {
        if (stats) stats->attempts = attempt;
        Bytes seed;
        seed.lbl("PQSpark/prover").raw(rnd).u32(attempt);
        Xof rng(seed);
        Transcript tr = base;
        const bool neg = rng.byte() & 1;
        const uint64_t b = neg ? R.q - 1 : 1;

        // ---- first message: t_A over s1' = b (s1 ‖ 1) and the c* rows ----
        std::vector<Poly> x1(S.m1 + 1, Poly{}), xm(S.row_t(), Poly{});
        for (std::size_t i = 0; i < S.m1; i++) for (std::size_t t = 0; t < D; t++) x1[i][t] = s1[i][t] ? b : 0;
        x1[S.bb()][0] = b;
        std::vector<int64_t> s2v(S.m2 * D);
        for (auto& v : s2v) v = int64_t(rng.uniform(3)) - 1;
        const std::vector<Poly> s2 = polys_of(R, s2v);
        const std::vector<Poly> tA = ajtai(key, x1, s2), Bs2 = bdlop(key, s2);
        std::vector<Poly> tc;
        for (std::size_t i = 0; i < n; i++)
            for (std::size_t t = 0; t < 8; t++) {
                Poly& mp = xm[S.row_c(i, t)];
                for (std::size_t c = 0; c < D; c++) mp[c] = R.mul(b, col[i][(4 + t) * D + c]);
                tc.push_back(R.padd(Bs2[S.row_c(i, t)], mp));
            }
        // Only the high part t_A1 of t_A = 2^D t_A1 + t_A2 is sent (LNP22 App. A).
        std::vector<Poly> tA1(S.ncm), tA2(S.ncm);
        for (std::size_t i = 0; i < S.ncm; i++)
            for (std::size_t t = 0; t < D; t++) {
                tA1[i][t] = power2round(tA[i][t], P.D);
                tA2[i][t] = R.from_i(int64_t(tA[i][t]) - int64_t(tA1[i][t] << P.D));
            }
        {
            BitWriter bw;
            bw.polys(tA1, P.t1bits);
            bw.polys(tc, L);
            tr.msgs.push_back(std::move(bw.out));
        }

        // ---- recursion (BLOOM Figs. 8-9): one challenge per level for all inputs, one fold per distinct set ----
        std::vector<Poly> tw(K * n), twl;
        C.phi.clear();
        std::vector<std::vector<uint16_t>> T(C.uniq.size());
        for (std::size_t j = 0; j < K; j++) {
            twl.clear();
            if (n) {
                C.phi.push_back(C.draw_phi(tr, j + 1));
                for (std::size_t u = 0; u < T.size(); u++)
                    T[u] = j == 0 ? bloom::fold_step(C.phi[0], C.uniq[u]->cols, COL * D) : bloom::fold_step(C.phi[j], T[u], D);
                const std::size_t Mc = N >> (3 * (j + 1)); // columns of T_{j+1}
                for (std::size_t i = 0; i < n; i++) {
                    Poly& wp = xm[S.row_w(i, j)];
                    const uint16_t* src = &T[C.set_of[i]][(w.ins[i].index % Mc) * D];
                    for (std::size_t t = 0; t < D; t++) wp[t] = R.mul(b, src[t]);
                    twl.push_back(R.padd(Bs2[S.row_w(i, j)], wp));
                    tw[j * n + i] = twl.back();
                }
            }
            if (j + 1 < K) tr.msgs.push_back(pack(twl, L));
        }
        C.Tk = std::move(T);

        // ---- range proof: mask, R, response ----
        std::vector<int64_t> ye(RP);
        for (auto& v : ye) v = rng.gauss(S.ge);
        std::vector<Poly> tye;
        for (std::size_t t = 0; t < NY; t++) {
            for (std::size_t c = 0; c < D; c++) xm[S.row_y(t)][c] = R.from_i(ye[t * D + c]);
            tye.push_back(R.padd(Bs2[S.row_y(t)], xm[S.row_y(t)]));
        }
        append(twl, tye);
        tr.msgs.push_back(pack(twl, L));
        C.draw_R(tr);
        const std::size_t rc = S.m1 * D;
        std::vector<int64_t> ve(RP, 0); // b R e, the signed shift
        unsigned __int128 vnorm2 = 0;
        for (std::size_t j = 0; j < RP; j++) {
            const int8_t* row = &C.Rm[j * rc];
            int64_t acc = 0;
            for (std::size_t i = 0; i < S.m1; i++)
                for (std::size_t t = 0; t < D; t++) acc += row[i * D + t] * int(s1[i][t]);
            vnorm2 += uint64_t(acc * acc); // |acc| <= m1 d < 2^16
            ve[j] = neg ? -acc : acc;
        }
        if (vnorm2 > (unsigned __int128)337 * enorm2) { if (stats) stats->rej_shift++; continue; } // restart on a large range-proof shift (spec; probability < 2^-122)
        C.ze.resize(RP);
        for (std::size_t j = 0; j < RP; j++) C.ze[j] = ye[j] + ve[j];

        // ---- garbage for the Type-2 batch, batching challenges, garbage openings ----
        std::vector<Poly> tg;
        for (std::size_t j = 0; j < NG; j++) {
            Poly g;
            for (auto& c : g) c = rng.uniform(R.q);
            g[0] = g[D / 2] = 0;
            xm[S.row_g(j)] = g;
            tg.push_back(R.padd(Bs2[S.row_g(j)], g));
        }
        {
            BitWriter bw;
            bw.rice_vec(C.ze, P.ke);
            bw.polys(tg, L);
            if (bw.over) { if (stats) stats->rej_norm++; continue; }
            tr.msgs.push_back(std::move(bw.out));
        }
        C.draw_gamma(tr);
        {
            std::vector<NttPoly> X(x1.size()), XM(S.row_g(0));
            for (std::size_t i = 0; i < x1.size(); i++) X[i] = R.ntt(x1[i]);
            for (std::size_t i = 0; i < XM.size(); i++) XM[i] = R.ntt(xm[i]);
            std::vector<Poly> HQ2, HL1;
            C.hparts(x1, xm, X, XM, HQ2, HL1);
            C.h.assign(NG, Poly{});
            for (std::size_t j = 0; j < NG; j++)
                C.h[j] = R.padd(R.padd(xm[S.row_g(j)], HQ2[j]), R.padd(HL1[j], C.hk0(j)));
        }
        {
            BitWriter bw; // coefficients 0 and d/2 of each h_j are zero by the trace trick and are not sent
            for (auto& p : C.h) for (std::size_t t = 0; t < D; t++) if (t != 0 && t != D / 2) bw.bits(p[t], L);
            tr.msgs.push_back(std::move(bw.out));
        }
        C.draw_mu(tr);

        // ---- quadratic proof (LNP22 Fig. 6): masks, garbage of the batched relation, challenge ----
        std::vector<int64_t> y1v((S.m1 + 1) * D), y2v(S.m2 * D);
        for (std::size_t i = 0; i < S.m1 * D; i++) y1v[i] = rng.gauss(S.g1);
        for (std::size_t i = S.m1 * D; i < y1v.size(); i++) y1v[i] = rng.gauss(S.gb);
        for (auto& v : y2v) v = rng.gauss(S.g2);
        const std::vector<Poly> y1 = polys_of(R, y1v), y2 = polys_of(R, y2v);
        const std::vector<Poly> wv = ajtai(key, y1, y2), By2 = bdlop(key, y2);
        std::vector<Poly> ym(S.row_t()), sym(S.row_t()), sy1(S.m1 + 1);
        for (std::size_t i = 0; i < S.row_t(); i++) { ym[i] = R.pneg(By2[i]); sym[i] = R.padd(xm[i], ym[i]); }
        for (std::size_t i = 0; i <= S.m1; i++) sy1[i] = R.padd(x1[i], y1[i]);
        const Poly one = R.constant(1);
        const Poly g0 = C.F(y1, ym, Poly{});
        const Poly g1 = R.psub(C.F(sy1, sym, one), g0); // F(s, 1) = 0 on a witness
        if (stats && stats->check_relations && C.F(x1, xm, one) != Poly{})
            throw std::logic_error("the witness does not satisfy the batched relation");
        const std::vector<Poly> tv = {R.padd(Bs2[S.row_t()], g1), R.padd(g0, By2[S.row_t()])};
        // The challenge is hashed from the high part w1 of w (LNP22 Fig. 18); w1 itself is never sent.
        std::vector<Poly> w1(S.ncm);
        std::vector<int64_t> w0(S.ncm * D);
        for (std::size_t i = 0; i < S.ncm; i++)
            for (std::size_t t = 0; t < D; t++) {
                const Dec dc = decompose(wv[i][t], R.q, P.gamma);
                w1[i][t] = dc.hi;
                w0[i * D + t] = dc.lo;
            }
        const Bytes tvb = pack(tv, L);
        tr.msgs.push_back(pack(w1, P.w1bits));
        tr.msgs.back().raw(tvb);
        Xof cx = tr.round(K + 4);
        const std::array<int8_t, D> c = challenge_c(cx);
        const NttPoly ch = R.ntt(challenge_poly(R, c));

        // ---- responses and rejection ----
        // One joint bimodal step over (z1, z_b, z_e): every block's shift is b times a vector that does not
        // depend on b (soundness document, Lemma Z). z2 has its own step: s2 is fresh and symmetric each attempt.
        std::vector<int64_t> z1 = y1v, z2 = y2v;
        // Integer inner products per block, then the acceptance probabilities in fixed point (gauss.h).
        int64_t d1 = 0, db = 0, de = 0, d2 = 0;
        uint64_t v1 = 0, vb = 0, vE = 0, v2 = 0;
        for (std::size_t i = 0; i <= S.m1; i++) {
            NttPoly t{};
            ntt_mul_acc(t, ch, R.ntt(x1[i]));
            const Poly p = R.intt(t);
            int64_t& dd = i < S.m1 ? d1 : db;
            uint64_t& vq = i < S.m1 ? v1 : vb;
            for (std::size_t tt = 0; tt < D; tt++) {
                const int64_t v = R.centre(p[tt]);
                z1[i * D + tt] += v;
                dd += z1[i * D + tt] * v;
                vq += uint64_t(v * v);
            }
        }
        for (std::size_t j = 0; j < RP; j++) { de += C.ze[j] * ve[j]; vE += uint64_t(ve[j] * ve[j]); }
        for (std::size_t i = 0; i < S.m2; i++) {
            NttPoly t{};
            ntt_mul_acc(t, ch, R.ntt(s2[i]));
            const Poly p = R.intt(t);
            for (std::size_t tt = 0; tt < D; tt++) {
                const int64_t v = R.centre(p[tt]);
                z2[i * D + tt] += v;
                d2 += z2[i * D + tt] * v;
                v2 += uint64_t(v * v);
            }
        }
        const gauss::Block bj[3] = {{d1, v1, S.g1.invSigma2}, {db, vb, S.gb.invSigma2}, {de, vE, S.ge.invSigma2}};
        const gauss::Block bz[1] = {{d2, v2, S.g2.invSigma2}};
        const uint64_t a3 = gauss::bernoulli(rng, gauss::accept_prob(gauss::fx(gauss::LN_M3), bj, 3));
        const uint64_t a2 = gauss::bernoulli(rng, gauss::accept_prob(gauss::fx(gauss::LN_M2), bz, 1));
        const bool ok3 = a3 != 0, ok2 = a2 != 0; // both trials are always made
        if (stats) { stats->rej_joint += !ok3; stats->rej_z2 += !ok2; }
        if (!ok3 || !ok2) continue;
        // The verifier's norm checks hold except with small probability; restart rather than emit a proof that fails.
        const std::vector<int64_t> z1m(z1.begin(), z1.begin() + std::ptrdiff_t(S.m1 * D)), zb(z1.begin() + std::ptrdiff_t(S.m1 * D), z1.end());
        // Compression of the response: the last n_cm polynomials of z2 become z22 - c t_A2 - w0 and are replaced
        // by a hint; the verifier recomputes that vector as u and bounds ||(z21, u)|| (LNP22 Thm A.2).
        std::vector<int64_t> z21(z2.begin(), z2.begin() + std::ptrdiff_t(S.m2a * D)), u(S.ncm * D), hint(S.ncm * D);
        for (std::size_t i = 0; i < S.ncm; i++) {
            NttPoly t{};
            ntt_mul_acc(t, ch, R.ntt(tA2[i]));
            const Poly ct = R.intt(t);
            for (std::size_t tt = 0; tt < D; tt++) {
                const std::size_t k = i * D + tt;
                u[k] = z2[S.m2a * D + k] - R.centre(ct[tt]) - w0[k];
                const uint64_t r = R.from_i(int64_t(P.gamma * w1[i][tt]) - u[k]); // = A1 z1 + A2' z21 - c 2^D t_A1
                int64_t h = int64_t((w1[i][tt] + mh - decompose(r, R.q, P.gamma).hi) % mh);
                if (uint64_t(h) > mh / 2) h -= int64_t(mh);
                hint[k] = h;
            }
        }
        std::vector<int64_t> z2u = z21;
        append(z2u, u);
        if (stats) for (int64_t h : hint) stats->hint_abs[std::min<int64_t>(3, h < 0 ? -h : h)]++;
        if (stats && stats->check_relations) { // Lemma C's map: (z21, u) answers the uncompressed equation for 2^D t_A1, gamma w1
            std::vector<int64_t> zz(z2u.begin(), z2u.end());
            std::vector<Poly> lhs = ajtai(key, polys_of(R, z1), polys_of(R, zz));
            for (std::size_t i = 0; i < S.ncm; i++) {
                Poly t1;
                for (std::size_t t = 0; t < D; t++) t1[t] = (tA1[i][t] << P.D) % R.q;
                NttPoly a{};
                ntt_mul_acc(a, ch, R.ntt(t1));
                const Poly ct = R.intt(a);
                for (std::size_t t = 0; t < D; t++)
                    if (lhs[i][t] != R.add(R.mul(P.gamma % R.q, w1[i][t]), ct[t])) throw std::logic_error("compressed response does not map to an uncompressed one");
            }
        }
        // The verifier's norm checks hold except with small probability; restart rather than emit a proof that fails.
        if (norm2(z1m) > P.B1sq || norm2(zb) > P.Bbsq || norm2(z2u) > P.B2sq || norm2(C.ze) > P.Besq) {
            if (stats) stats->rej_norm++;
            continue;
        }

        // ---- proof bytes: the messages in order, t and its mask, c, the responses, zero padding to the fixed length ----
        Bytes out;
        for (std::size_t i = 0; i + 1 < tr.msgs.size(); i++) out.raw(tr.msgs[i]);
        out.raw(tvb);
        BitWriter bw;
        for (std::size_t i = 0; i < D / 2; i++) bw.bits(uint64_t(c[i] + KAPPA), 5);
        bw.rice_vec(z1m, P.k1);
        bw.rice_vec(zb, P.kb);
        bw.rice_vec(z21, P.k2);
        bw.rice_vec(hint, P.kh);
        out.raw(bw.out);
        if (bw.over || out.size() > P.len) { if (stats) stats->rej_len++; continue; } // does not fit the fixed length
        if (stats) stats->unpadded = out.size();
        out.resize(P.len, 0);
        return out;
    }
}

bool verify(const TxStatement& st, std::span<const uint8_t> proof) {
    if (!statement_ok(st)) return false;
    const std::size_t n = st.sets.size(), m = st.outs.size();
    const Keys& key = keys_for(n, m);
    const Shape& S = key.S;
    const Rq& R = S.R;
    Ctx C(key, st);

    const ShapeRow& P = S.P;
    const std::optional<Parsed> parsed = parse(S, proof);
    if (!parsed) return false;
    const Parsed& X = *parsed;
    const auto& [tA1, tc, tw, tye, tg, hh, tv, zev, z1m, zb, z21, hint, c, pmsgs, tvb] = X;
    C.ze = zev;
    C.h = hh;
    Transcript tr;
    tr.xenc = enc_statement(S, st);
    tr.msgs = pmsgs;

    if (norm2(z1m) > P.B1sq || norm2(zb) > P.Bbsq || norm2(C.ze) > P.Besq) return false; // B_b = 2 sigma_b sqrt(2 d)

    std::vector<std::vector<uint16_t>> T(C.uniq.size());
    for (std::size_t j = 0; j < K; j++)
        if (n) {
            C.phi.push_back(C.draw_phi(tr, j + 1)); // round j + 1 reads the first j + 1 messages only
            for (std::size_t u = 0; u < T.size(); u++)
                T[u] = j == 0 ? bloom::fold_step(C.phi[0], C.uniq[u]->cols, COL * D) : bloom::fold_step(C.phi[j], T[u], D);
        }
    C.Tk = std::move(T);
    C.draw_R(tr);
    C.draw_gamma(tr);
    C.draw_mu(tr);
    const Poly cp = challenge_poly(R, c);
    const NttPoly ch = R.ntt(cp);

    // Masked openings of the BDLOP messages: c t_i - b_i z2 = c m_i - b_i y2.
    std::vector<int64_t> z1 = z1m;
    z1.insert(z1.end(), zb.begin(), zb.end());
    std::vector<int64_t> z2 = z21;
    z2.resize(S.m2 * D, 0); // the last n_cm polynomials are not sent
    const std::vector<Poly> Z1 = polys_of(R, z1), Z2 = polys_of(R, z2);
    const std::vector<Poly> Bz2 = bdlop(key, Z2);
    auto open = [&](std::size_t row, const Poly& t) {
        NttPoly a{};
        ntt_mul_acc(a, ch, R.ntt(t));
        return R.psub(R.intt(a), Bz2[row]);
    };
    std::vector<Poly> zm(S.row_t());
    for (std::size_t i = 0; i < 8 * n; i++) zm[i] = open(i, tc[i]);
    for (std::size_t i = 0; i < K * n; i++) zm[8 * n + i] = open(8 * n + i, tw[i]);
    for (std::size_t t = 0; t < NY; t++) zm[S.row_y(t)] = open(S.row_y(t), tye[t]);
    for (std::size_t j = 0; j < NG; j++) zm[S.row_g(j)] = open(S.row_g(j), tg[j]);
    const Poly f = open(S.row_t(), tv[0]);
    if (R.psub(C.F(Z1, zm, cp), f) != tv[1]) return false;

    // Compressed Ajtai check (LNP22 Fig. 18): r = A1 z1 + A2' z21 - c 2^D t_A1, w1 = UseGHint(h, r),
    // u = gamma w1 - r, and (z21, u) must be short. u stands in for the response that was not sent (Lemma C).
    const uint64_t mh = (R.q - 1) / P.gamma;
    std::vector<Poly> w1 = ajtai(key, Z1, Z2);
    std::vector<int64_t> z2u = z21;
    for (std::size_t i = 0; i < S.ncm; i++) {
        Poly t1;
        for (std::size_t t = 0; t < D; t++) t1[t] = (tA1[i][t] << P.D) % R.q;
        NttPoly a{};
        ntt_mul_acc(a, ch, R.ntt(t1));
        const Poly r = R.psub(w1[i], R.intt(a));
        for (std::size_t t = 0; t < D; t++) {
            const int64_t h = hint[i * D + t];
            w1[i][t] = uint64_t(int64_t(decompose(r[t], R.q, P.gamma).hi) + h + int64_t(mh)) % mh;
            z2u.push_back(R.centre(R.from_i(int64_t(P.gamma * w1[i][t]) - int64_t(r[t]))));
        }
    }
    if (norm2(z2u) > P.B2sq) return false;
    tr.msgs.push_back(pack(w1, P.w1bits));
    tr.msgs.back().raw(tvb);
    Xof cx = tr.round(K + 4);
    return challenge_c(cx) == c;
}

} // namespace pqspark
