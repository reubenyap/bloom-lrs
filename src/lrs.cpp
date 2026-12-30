// BLOOM linkable ring signature: prover and verifier. See include/bloom/lrs.h and README.md for the
// protocol layout and where it differs from the papers.
#include "bloom/lrs.h"
#include "gaussian.h"
#include "wipe.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <thread>
#include <string_view>
#include <utility>

#include "bloom/shake.h"
#include "proof_io.h"

namespace bloom {
namespace {

using detail::WipeOnExit;

thread_local unsigned signing_threads = 0;

constexpr std::size_t DT = 8;            // d~, selector length for levels 1..k
constexpr std::size_t L = 8;             // challenges per recursion level, L * DT = D
constexpr std::size_t LAMBDA = 8;        // Type-2 batching rows (soundness q1^-8 ~ 2^-128)
constexpr std::size_t NG = LAMBDA / 2;   // garbage polynomials after the trace trick (LNP22 Sec. 4.4)
constexpr std::size_t RP = 256;          // range-proof projection dimension
constexpr std::size_t NY = RP / D;       // polynomials holding the range-proof mask
constexpr int KAPPA = 8;
constexpr uint64_t ETA = 140;
// The verifier uses integers only: (GAMMA1 * ETA)^2 = (GAMMA2 * ETA)^2 = 28224, GAMMA3^2 = 1, TBOUND^2 = 1.64^2 = 26896 / 10^4.
constexpr uint64_t GE2 = 28224, TB2_NUM = 26896, TB2_DEN = 10000;
constexpr uint32_t INV4 = uint32_t(uint64_t(INV2) * INV2 % Q);

// BDLOP row layout (rows of Bm): message rows first, then the quadratic-garbage commitment t.
struct Rows {
    std::size_t k;
    std::size_t sign() const { return 0; }
    std::size_t w(std::size_t j) const { return 1 + j; } // j = 0..k-1 holds w'_{j+1}
    std::size_t y(std::size_t t) const { return 1 + k + t; }
    std::size_t g(std::size_t j) const { return 1 + k + NY + j; }
    std::size_t msg() const { return 1 + k + NY + NG; } // number of message rows
    std::size_t t() const { return msg(); }
    std::size_t total() const { return msg() + 1; }
};

// ---------- small helpers ----------

Poly const_poly(uint32_t v) { Poly p{}; p[0] = v; return p; }
Poly poly_of(const int64_t* v) { Poly p; for (std::size_t i = 0; i < D; i++) p[i] = from_int(v[i]); return p; }
Poly poly_of(const uint32_t* v) { Poly p; std::memcpy(p.data(), v, sizeof p); return p; }
void add_to(Poly& a, const Poly& b) { a = poly_add(a, b); }
Poly mul_ones(const Poly& a) { // a * (1 + X + ... + X^{d-1}): coefficient j is sum_{i<=j} a_i - sum_{i>j} a_i
    uint64_t total = 0;
    for (auto c : a) total += c;
    const uint32_t tot = uint32_t(total % Q);
    Poly r;
    uint32_t pre = 0;
    for (std::size_t j = 0; j < D; j++) { pre = add_q(pre, a[j]); r[j] = sub_q(add_q(pre, pre), tot); }
    return r;
}
Poly tr(const Poly& a) { return poly_scale(poly_add(a, sigma(a)), INV2); } // sigma-trace (LNP22 Lemma 4.7)

PolyVec matvec(const std::vector<NttPoly>& M, std::size_t rows, std::size_t cols, const Poly* x) {
    std::vector<NttPoly> xh(cols);
    WipeOnExit clear_xh(xh);
    for (std::size_t j = 0; j < cols; j++) xh[j] = to_ntt(x[j]);
    PolyVec out(rows);
    for (std::size_t r = 0; r < rows; r++) {
        NttPoly acc{};
        WipeOnExit clear_acc(acc.v);
        for (std::size_t j = 0; j < cols; j++) ntt_mul_acc(acc, M[r * cols + j], xh[j]);
        out[r] = from_ntt(acc);
    }
    return out;
}

Shake128 xof(const Seed& seed, std::string_view label, uint32_t extra = 0) {
    std::vector<uint8_t> in;
    in.reserve(seed.size() + label.size() + 4);
    WipeOnExit clear_input(in);
    in.insert(in.end(), seed.begin(), seed.end());
    in.insert(in.end(), label.begin(), label.end());
    for (int i = 0; i < 4; i++) in.push_back(uint8_t(extra >> (8 * i)));
    return Shake128(in);
}

// Bind the masks to fresh randomness, the statement, the signer position and the secret.
// Release the input as soon as SHAKE has absorbed it, before the first signing attempt.
Shake128 signing_rng(const Seed& rnd, const Seed& statement, std::size_t index, const SecretKey& sk) {
    std::vector<uint8_t> in = {'s', 'i', 'g', 'n', 2}; // Separate the new sampler's private stream.
    in.reserve(in.size() + rnd.size() + statement.size() + 8 + sk.s.size());
    WipeOnExit clear_input(in);
    in.insert(in.end(), rnd.begin(), rnd.end());
    in.insert(in.end(), statement.begin(), statement.end());
    for (int i = 0; i < 8; i++) in.push_back(uint8_t(uint64_t(index) >> (8 * i)));
    in.insert(in.end(), sk.s.begin(), sk.s.end());
    return Shake128(in);
}

PolyVec uniform_polys(Shake128& x, std::size_t count, uint32_t mod) {
    PolyVec v(count);
    for (auto& p : v) for (auto& c : p) c = x.uniform_mod(mod);
    return v;
}

// Exact: every caller's coefficients are below 2^19 (Rice decoding caps them), so the sum stays below 2^52.
uint64_t norm2(const std::vector<int64_t>& v) { uint64_t s = 0; for (auto x : v) s += uint64_t(x * x); return s; }

std::vector<int64_t> centered_vec(const PolyVec& v) {
    std::vector<int64_t> out;
    out.reserve(v.size() * D + 1); // Leave room for the sign without reallocating.
    for (auto& p : v) for (auto c : p) out.push_back(centered(c));
    return out;
}

PolyVec polys_of(const std::vector<int64_t>& v) {
    PolyVec out(v.size() / D);
    for (std::size_t i = 0; i < out.size(); i++) out[i] = poly_of(&v[i * D]);
    return out;
}

void put_polys(std::vector<uint8_t>& out, const PolyVec& v) {
    for (auto& p : v) for (auto c : p) for (int i = 0; i < 4; i++) out.push_back(uint8_t(c >> (8 * i)));
}

// ---------- Fiat-Shamir transcript: a hash chain, each item absorbed once ----------

struct Transcript {
    Seed st{};
    void absorb(uint8_t label, const std::vector<uint8_t>& data, std::span<const uint8_t> message = {}) {
        std::vector<uint8_t> in;
        in.reserve(st.size() + 1 + data.size());
        WipeOnExit clear_input(in);
        in.insert(in.end(), st.begin(), st.end());
        in.push_back(label);
        in.insert(in.end(), data.begin(), data.end());
        Shake128(in, {}, message).squeeze(st);
    }
    void absorb(uint8_t label, const PolyVec& v) { std::vector<uint8_t> b; put_polys(b, v); absorb(label, b); }
    Shake128 challenge(uint8_t label) const {
        std::vector<uint8_t> in(st.begin(), st.end());
        in.push_back(label);
        in.push_back(0xff);
        return Shake128(in);
    }
};

// Exact test of c in C: ||c^64||_1 <= eta^64. Coefficients of c^(2^j) are below ||c||_1^(2^j) <= 504^(2^j) < 2^(9 * 2^j),
// so those of c^64 and their sum stay below 2^583: magnitudes fit 10 64-bit limbs, kept with a separate sign.
// Integers only, so every platform draws the same challenge (a floating-point log here could differ in its last bit).
constexpr std::size_t BL = 10;
using Big = std::array<uint64_t, BL>;

std::size_t limbs(const Big& a) { std::size_t n = BL; while (n && !a[n - 1]) n--; return n; }
bool big_less(const Big& a, const Big& b) {
    for (std::size_t i = BL; i--;) if (a[i] != b[i]) return a[i] < b[i];
    return false;
}
void big_add(Big& a, const Big& b) {
    unsigned __int128 c = 0;
    for (std::size_t i = 0; i < BL; i++) { c += (unsigned __int128)a[i] + b[i]; a[i] = uint64_t(c); c >>= 64; }
}
void big_sub(Big& a, const Big& b) { // a -= b, a >= b
    uint64_t borrow = 0;
    for (std::size_t i = 0; i < BL; i++) {
        const uint64_t t = a[i] - b[i] - borrow;
        borrow = (a[i] < b[i]) || (a[i] - b[i] < borrow);
        a[i] = t;
    }
}
void big_mul_acc(Big& acc, const Big& a, const Big& b, std::size_t n) { // acc += a * b, a and b below 2^(64 n)
    for (std::size_t i = 0; i < n; i++) {
        unsigned __int128 c = 0;
        std::size_t j = 0;
        for (; j < n && i + j < BL; j++) {
            c += (unsigned __int128)a[i] * b[j] + acc[i + j];
            acc[i + j] = uint64_t(c);
            c >>= 64;
        }
        for (std::size_t t = i + j; c && t < BL; t++) { c += acc[t]; acc[t] = uint64_t(c); c >>= 64; }
    }
}

bool in_challenge_set(const int64_t* c) {
    std::array<Big, D> mag{};
    std::array<bool, D> neg{};
    for (std::size_t i = 0; i < D; i++) { mag[i][0] = uint64_t(c[i] < 0 ? -c[i] : c[i]); neg[i] = c[i] < 0; }
    for (int sq = 0; sq < 6; sq++) { // v <- v^2 in Z[X]/(X^64 + 1)
        std::size_t n = 0;
        for (auto& m : mag) n = std::max(n, limbs(m));
        std::array<Big, D> pos{}, negacc{};
        for (std::size_t i = 0; i < D; i++) {
            if (!limbs(mag[i])) continue;
            for (std::size_t j = 0; j < D; j++) {
                if (!limbs(mag[j])) continue;
                std::size_t k = i + j;
                bool minus = neg[i] != neg[j];
                if (k >= D) { k -= D; minus = !minus; }
                big_mul_acc(minus ? negacc[k] : pos[k], mag[i], mag[j], n);
            }
        }
        for (std::size_t k = 0; k < D; k++) {
            neg[k] = big_less(pos[k], negacc[k]);
            if (neg[k]) { big_sub(negacc[k], pos[k]); mag[k] = negacc[k]; } else { big_sub(pos[k], negacc[k]); mag[k] = pos[k]; }
        }
    }
    Big l1{}, bound{};
    for (auto& m : mag) big_add(l1, m);
    bound[0] = 1;
    for (int i = 0; i < 64; i++) { Big e{}; big_mul_acc(e, bound, Big{uint64_t(ETA)}, BL); bound = e; } // 140^64 < 2^457
    return limbs(l1) && !big_less(bound, l1);
}

// Challenge c in C (BLOOM eq. 15): coefficients in [-kappa, kappa], sigma(c) = c, (||c^64||_1)^(1/64) <= eta.
Poly sample_challenge(const Seed& cseed) {
    Shake128 x(cseed);
    for (;;) {
        int64_t c[D] = {};
        for (std::size_t i = 0; i < D / 2; i++) c[i] = int64_t(x.uniform_mod(2 * KAPPA + 1)) - KAPPA;
        for (std::size_t i = 1; i < D / 2; i++) c[D - i] = -c[i];
        if (in_challenge_set(c)) return poly_of(c);
    }
}

// ---------- bit-level encoding: raw words and Golomb-Rice for Gaussian coefficients ----------

struct BitWriter {
    std::vector<uint8_t> out;
    std::size_t nbits = 0;
    void bit(unsigned b) {
        if (nbits % 8 == 0) out.push_back(0);
        out.back() |= uint8_t(b << (nbits % 8));
        nbits++;
    }
    void bits(uint64_t v, int n) { for (int i = 0; i < n; i++) bit((v >> i) & 1); }
    void rice(int64_t v, int K) {
        const uint64_t a = uint64_t(v < 0 ? -v : v);
        for (uint64_t q = a >> K; q; q--) bit(1);
        bit(0);
        bits(a, K);
        if (a) bit(v < 0);
    }
    void polys(const PolyVec& v) { for (auto& p : v) for (auto c : p) bits(c, 32); }
    void rice_vec(const std::vector<int64_t>& v, int K) { for (auto x : v) rice(x, K); }
};

struct BitReader {
    std::span<const uint8_t> in;
    std::size_t pos = 0;
    bool ok = true;
    unsigned bit() {
        if (pos >= in.size() * 8) { ok = false; return 0; }
        unsigned b = (in[pos / 8] >> (pos % 8)) & 1;
        pos++;
        return b;
    }
    uint64_t bits(int n) { uint64_t v = 0; for (int i = 0; i < n; i++) v |= uint64_t(bit()) << i; return v; }
    int64_t rice(int K) {
        uint64_t q = 0;
        while (ok && bit()) if (++q > 48) { ok = false; return 0; }
        int64_t a = int64_t((q << K) | bits(K));
        return a && bit() ? -a : a;
    }
    PolyVec polys(std::size_t n) {
        PolyVec v(n);
        for (auto& p : v) for (auto& c : p) { c = uint32_t(bits(32)); if (c >= Q) ok = false; }
        return v;
    }
    std::vector<int64_t> rice_vec(std::size_t n, int K) { std::vector<int64_t> v(n); for (auto& x : v) x = rice(K); return v; }
};

int rice_k(uint64_t s_sq) { return (std::bit_width(s_sq) - 1) / 2; } // floor(log2 s) from s^2, in integers

// ---------- the proved statement (S1)-(S5) after batching ----------

// One Type-2 batching row r: G_r(x, c) = Q2 + c*L1 + c^2*K0, homogeneous of degree 2 in (x, c).
struct Row {
    // Public polynomials enter only through products, so they are kept in the NTT domain.
    NttPoly sga;              // sigma(gamma) on coefficients 1..d-1 of the sign b       (S1 integrality)
    uint32_t gb;              // weight of <x, x - 1> = 0                                (S1)-(S3) binary
    std::vector<uint32_t> gc; // selector sums, k+1                                      (S3)
    std::vector<NttPoly> sgd; // zero padding of u'_1..u'_k                              (S3)
    std::vector<NttPoly> srho;// sigma(R^T gamma), m1 polys                              range proof
    uint32_t rhob;            // R^T gamma on the sign's constant coefficient
    std::vector<NttPoly> sgy; // sigma(gamma) on the range mask, NY polys
    uint32_t k0;              // <gamma, z3>
    NttPoly pi1;              // sum_i gamma_i X^{(i-1) d~}, level 1                     (S5)
    std::vector<NttPoly> spsi;// sigma(psi) against A s': n polys                        (S5)
    std::vector<NttPoly> pis, spsis; // levels 2..k                                      (S5)
    NttPoly stau, sgk;        // last level: sigma(T_k^T gamma), sigma(gamma)            (S5)
};

struct Ctx {
    const PublicParams& pp;
    const Params& P;
    Rows rows;
    std::size_t rcols;
    std::vector<int8_t> R;              // RP x rcols range-proof challenge, entries in {-1, 0, 1}
    std::vector<uint16_t> phi0;         // L x nd recursion challenges, mod p
    std::vector<std::vector<uint16_t>> phis; // levels 2..k: L x D each, mod p
    std::vector<uint16_t> Tk;           // last folded matrix, D columns of length D (k >= 1)
    std::vector<Row> rows_;
    std::vector<NttPoly> mu;            // Type-1 batching
    PolyVec h, uq;                      // garbage openings, tag lifted to R_q
    Poly ones, sones;

    Ctx(const PublicParams& pp_) : pp(pp_), P(pp_.prm), rows{pp_.prm.k}, rcols(pp_.prm.m1 * D + 1) {
        for (auto& c : ones) c = 1;
        sones = sigma(ones);
    }

    void draw_R(Transcript& tr) {
        Shake128 x = tr.challenge(1);
        R.resize(RP * rcols);
        std::vector<uint8_t> buf((R.size() + 3) / 4);
        x.squeeze(buf);
        for (std::size_t i = 0; i < R.size(); i++) { // Bin_1: b1 - b2 for two fair bits
            unsigned two = buf[i / 4] >> (2 * (i % 4));
            R[i] = int8_t(int(two & 1) - int((two >> 1) & 1));
        }
    }

    void draw_phi0(Transcript& tr) {
        Shake128 x = tr.challenge(2);
        phi0.resize(L * P.n * D);
        for (auto& v : phi0) v = uint16_t(x.uniform_mod(bloom::P));
    }

    std::vector<uint16_t> draw_phis(Transcript& tr, std::size_t level) {
        Shake128 x = tr.challenge(uint8_t(10 + level));
        std::vector<uint16_t> v(L * D);
        for (auto& c : v) c = uint16_t(x.uniform_mod(bloom::P));
        return v;
    }

    void draw_gamma(Transcript& tr, const Ring& ring, const std::vector<int64_t>& z3) {
        Shake128 x = tr.challenge(3);
        const std::size_t k = P.k, m1 = P.m1, nd = P.n * D;
        auto u = [&] { return x.uniform_mod(Q); };
        auto vec = [&](std::size_t n) { std::vector<uint32_t> v(n); for (auto& c : v) c = u(); return v; };
        rows_.assign(LAMBDA, Row{});
        for (auto& r : rows_) {
            r.gb = u();
            r.gc = vec(k + 1);
            Poly ga{};
            for (std::size_t i = 1; i < D; i++) ga[i] = u();
            r.sga = to_ntt(sigma(ga));
            for (std::size_t i = 0; i < k; i++) {
                Poly gd{};
                for (std::size_t j = DT; j < D; j++) gd[j] = u();
                r.sgd.push_back(to_ntt(sigma(gd)));
            }
            const auto gf = vec(RP);
            // rho = R^T gamma. Gamma is split into 16-bit halves so int32 sums (< 2^24) vectorise.
            std::vector<int32_t> lo(rcols, 0), hi(rcols, 0);
            for (std::size_t j = 0; j < RP; j++) {
                const int8_t* row = &R[j * rcols];
                const int32_t gl = int32_t(gf[j] & 0xffff), gh = int32_t(gf[j] >> 16);
                for (std::size_t c = 0; c < rcols; c++) { lo[c] += row[c] * gl; hi[c] += row[c] * gh; }
            }
            std::vector<int64_t> rho(rcols);
            for (std::size_t c = 0; c < rcols; c++) rho[c] = int64_t(hi[c]) * 65536 + lo[c];
            for (std::size_t i = 0; i < m1; i++) r.srho.push_back(to_ntt(sigma(poly_of(&rho[i * D]))));
            r.rhob = from_int(rho[m1 * D]);
            for (std::size_t t = 0; t < NY; t++) r.sgy.push_back(to_ntt(sigma(poly_of(&gf[t * D]))));
            uint64_t k0 = 0;
            for (std::size_t j = 0; j < RP; j++) k0 = (k0 + uint64_t(gf[j]) * from_int(z3[j])) % Q;
            r.k0 = uint32_t(k0);

            // Membership (S5). Every check holds mod p, so its gammas are drawn mod p and the statement is
            // multiplied by q2 to make it a relation mod q.
            auto up = [&] { return uint16_t(x.uniform_mod(bloom::P)); };
            auto lift = [](const uint16_t* v) { Poly p; for (std::size_t t = 0; t < D; t++) p[t] = mul_q(v[t], Q2); return p; };
            std::vector<uint16_t> psi(nd);
            if (k == 0) { // T v' = A s' over Z_p^{nd}, batched by one gamma
                for (auto& c : psi) c = up();
                const auto tau = fold(psi, 1, ring.coeffs, nd); // N = D columns
                r.stau = to_ntt(sigma(lift(tau.data())));
            } else {
                std::vector<uint16_t> g1(L);
                for (auto& c : g1) c = up();
                Poly pi1{};
                for (std::size_t i = 0; i < L; i++) pi1[DT * i] = mul_q(g1[i], Q2);
                r.pi1 = to_ntt(pi1);
                for (std::size_t e = 0; e < nd; e++) {
                    uint64_t acc = 0;
                    for (std::size_t i = 0; i < L; i++) acc += uint64_t(g1[i]) * phi0[i * nd + e];
                    psi[e] = uint16_t(acc % bloom::P);
                }
                for (std::size_t lv = 0; lv + 1 < k; lv++) {
                    std::vector<uint16_t> gl(L), ps(D);
                    for (auto& c : gl) c = up();
                    Poly pi{};
                    for (std::size_t i = 0; i < L; i++) pi[DT * i] = mul_q(gl[i], Q2);
                    for (std::size_t t = 0; t < D; t++) {
                        uint64_t acc = 0;
                        for (std::size_t i = 0; i < L; i++) acc += uint64_t(gl[i]) * phis[lv][i * D + t];
                        ps[t] = uint16_t(acc % bloom::P);
                    }
                    r.pis.push_back(to_ntt(pi));
                    r.spsis.push_back(to_ntt(sigma(lift(ps.data()))));
                }
                std::vector<uint16_t> gk(D);
                for (auto& c : gk) c = up();
                r.stau = to_ntt(sigma(lift(fold(gk, 1, Tk, D).data())));
                r.sgk = to_ntt(sigma(lift(gk.data())));
            }
            for (std::size_t i = 0; i < P.n; i++) r.spsi.push_back(to_ntt(sigma(lift(&psi[i * D]))));
        }
    }
    void draw_mu(Transcript& tr) {
        Shake128 x = tr.challenge(4);
        mu = to_ntt(uniform_polys(x, P.nB + NG, Q));
    }

    // Per garbage polynomial j: H_j = Tr(G_2j) + X^{d/2} Tr(G_2j+1), split into its Q2 and L1 parts.
    void hparts(const PolyVec& x1, const PolyVec& xm, const Poly& c, PolyVec& HQ2, PolyVec& HL1) const {
        const std::size_t k = P.k, m = P.m, m1 = P.m1;
        const Poly& b = xm[rows.sign()];
        const Poly co = mul_ones(c);
        Poly bo = mul_ones(b);
        Poly half = poly_scale(poly_sub(co, bo), INV2);                    // (c - b) 1 / 2
        Poly halfm = poly_scale(poly_sub(Poly{}, poly_add(co, bo)), INV2); // (-c - b) 1 / 2
        WipeOnExit clear_bo(bo), clear_half(half), clear_halfm(halfm);
        // Binary: sum_i <x_i, x_i - 1> + ((b0)^2 - 1)/4 with x_i = s'_i + (1 - b) 1 / 2   (homogenised in c)
        NttPoly acc{};
        WipeOnExit clear_acc(acc.v);
        for (std::size_t i = 0; i < m1; i++)
            ntt_mul_acc(acc, to_ntt(sigma(poly_add(x1[i], half))), to_ntt(poly_add(x1[i], halfm)));
        Poly pbin = poly_add(from_ntt(acc), poly_scale(poly_sub(poly_mul(sigma(b), b), poly_mul(c, c)), INV4));
        WipeOnExit clear_pbin(pbin);
        PolyVec psel(k + 1); // sigma(1) u' - b = sigma(1 sigma(u')) - b
        WipeOnExit clear_psel(psel);
        for (std::size_t i = 0; i <= k; i++) psel[i] = poly_sub(sigma(mul_ones(sigma(x1[m + i]))), b);
        auto X1 = to_ntt(x1);
        WipeOnExit clear_X1(X1);
        auto XM = to_ntt(xm);
        WipeOnExit clear_XM(XM);
        auto Ax = matvec(pp.Ah, P.n, m, x1.data());
        WipeOnExit clear_Ax(Ax);
        auto As = to_ntt(Ax);
        WipeOnExit clear_As(As);
        std::vector<NttPoly> UW(k); // u'_i sigma(w'_i), reduced mod q then transformed again
        WipeOnExit clear_UW(UW);
        for (std::size_t i = 0; i < k; i++) {
            NttPoly t{};
            WipeOnExit clear_t(t.v);
            ntt_mul_acc(t, X1[m + i], to_ntt(sigma(xm[rows.w(i)])));
            UW[i] = to_ntt(from_ntt(t));
        }

        PolyVec G2(LAMBDA), G1(LAMBDA);
        WipeOnExit clear_G2(G2), clear_G1(G1);
        for (std::size_t r = 0; r < LAMBDA; r++) {
            const Row& R_ = rows_[r];
            NttPoly aq{}, ab{}, al{}, an{}; // quadratic, quadratic-times-b, linear, negated linear
            WipeOnExit clear_aq(aq.v), clear_ab(ab.v), clear_al(al.v), clear_an(an.v);
            ntt_mul_acc(al, R_.sga, XM[rows.sign()]);
            for (std::size_t i = 0; i < k; i++) ntt_mul_acc(al, R_.sgd[i], X1[m + i]);
            for (std::size_t i = 0; i < m1; i++) ntt_mul_acc(an, R_.srho[i], X1[i]);
            for (std::size_t t = 0; t < NY; t++) ntt_mul_acc(an, R_.sgy[t], XM[rows.y(t)]);
            Poly& q2 = G2[r];
            q2 = poly_scale(pbin, R_.gb);
            if (k == 0) { // T' v' - A' s'
                ntt_mul_acc(al, R_.stau, X1[m]);
                for (std::size_t i = 0; i < P.n; i++) ntt_mul_acc(an, R_.spsi[i], As[i]);
            } else {      // u'_1 sigma(w'_1) against b <psi, A s'>, then each level, then T_k v' = w'_k
                ntt_mul_acc(aq, R_.pi1, UW[0]);
                for (std::size_t i = 0; i < P.n; i++) ntt_mul_acc(ab, R_.spsi[i], As[i]);
                for (std::size_t lv = 0; lv + 1 < k; lv++) {
                    ntt_mul_acc(aq, R_.pis[lv], UW[lv + 1]);
                    ntt_mul_acc(ab, R_.spsis[lv], XM[rows.w(lv)]);
                }
                ntt_mul_acc(al, R_.stau, X1[m + k]);
                ntt_mul_acc(an, R_.sgk, XM[rows.w(k - 1)]);
                q2 = poly_add(q2, poly_sub(from_ntt(aq), poly_mul(b, from_ntt(ab))));
            }
            Poly& l1 = G1[r];
            l1 = poly_sub(poly_sub(from_ntt(al), from_ntt(an)), poly_scale(b, R_.rhob));
            for (std::size_t i = 0; i <= k; i++) add_to(l1, poly_scale(psel[i], R_.gc[i]));
        }
        HQ2.assign(NG, Poly{});
        HL1.assign(NG, Poly{});
        for (std::size_t j = 0; j < NG; j++) {
            HQ2[j] = poly_add(tr(G2[2 * j]), mul_xk(tr(G2[2 * j + 1]), D / 2));
            HL1[j] = poly_add(tr(G1[2 * j]), mul_xk(tr(G1[2 * j + 1]), D / 2));
        }
    }

    Poly hk0(std::size_t j) const {
        return poly_add(const_poly(rows_[2 * j].k0), mul_xk(const_poly(rows_[2 * j + 1].k0), D / 2));
    }

    // f = sum_j mu_j (c g_j + H_j - c^2 h_j) + c * tag, homogenised: F(c s + y, c) = c^2 f(s) + c g1 + g0.
    Poly F(const PolyVec& x1, const PolyVec& xm, const Poly& c) const {
        PolyVec HQ2, HL1;
        WipeOnExit clear_HQ2(HQ2), clear_HL1(HL1);
        hparts(x1, xm, c, HQ2, HL1);
        const Poly& b = xm[rows.sign()];
        PolyVec Bs = matvec(pp.Bh, P.nB, P.m, x1.data());
        WipeOnExit clear_Bs(Bs);
        NttPoly fq{}, fl{}, fk{};
        WipeOnExit clear_fq(fq.v), clear_fl(fl.v), clear_fk(fk.v);
        for (std::size_t r = 0; r < P.nB; r++) // tag (S4) as a Type-1 relation: q2 (B s' - u b) = 0 over R_q
            ntt_mul_acc(fl, mu[r], to_ntt(poly_scale(poly_sub(Bs[r], poly_mul(uq[r], b)), Q2)));
        for (std::size_t j = 0; j < NG; j++) {
            const NttPoly& mj = mu[P.nB + j];
            ntt_mul_acc(fq, mj, to_ntt(HQ2[j]));
            ntt_mul_acc(fl, mj, to_ntt(poly_add(xm[rows.g(j)], HL1[j])));
            ntt_mul_acc(fk, mj, to_ntt(poly_sub(hk0(j), h[j])));
        }
        return poly_add(from_ntt(fq), poly_mul(c, poly_add(from_ntt(fl), poly_mul(c, from_ntt(fk)))));
    }
};

Transcript statement(const PublicParams& pp, const Seed& digest, const std::vector<uint16_t>& tag,
                     std::span<const uint8_t> msg) {
    const Params& P = pp.prm;
    std::vector<uint8_t> in = {'B', 'L', 'O', 'O', 'M', '-', 'L', 'R', 'S', 0, uint8_t(P.set), uint8_t(P.k), P.sec128};
    in.insert(in.end(), pp.seed.begin(), pp.seed.end());
    in.insert(in.end(), digest.begin(), digest.end());
    for (auto c : tag) { in.push_back(uint8_t(c)); in.push_back(uint8_t(c >> 8)); }
    for (int i = 0; i < 8; i++) in.push_back(uint8_t(uint64_t(msg.size()) >> (8 * i)));
    // The message follows its length in the same SHAKE input, without a staging copy.
    Transcript tr;
    tr.absorb(0, in, msg);
    return tr;
}

PolyVec lift_tag(const std::vector<uint16_t>& tag) {
    PolyVec u(tag.size() / D);
    for (std::size_t i = 0; i < tag.size(); i++) u[i / D][i % D] = tag[i];
    return u;
}

} // namespace

Params make_params(int set, unsigned k, bool sec128) {
    Params p;
    p.set = set;
    p.k = k;
    p.sec128 = sec128;
    switch (set) {
    case 0: p.n = 1; p.nB = 1; p.m = 12; break;
    case 1: p.n = 2; p.nB = 2; p.m = 16; break;
    case 2: p.n = 2; p.nB = 2; p.m = 18; break;
    default: throw std::invalid_argument("parameter set must be 0, 1 or 2");
    }
    const std::size_t ell = k + 1; // BDLOP rows counted by BLOOM.pdf Sec. 6: sign + one per level
    p.ncm = sec128 ? 21 : 18;
    p.m1 = p.m + k + 1;
    p.m2 = (sec128 ? 60 : 53) + ell;
    p.s1sq = GE2 * (p.m * D + k + 1);       // s1 = gamma1 eta sqrt(md + k + 1)
    p.s2sq = GE2 * (p.m2 * D);              // s2 = gamma2 nu eta sqrt(m2 d), nu = 1
    p.s3sq = 337 * (p.m * D + k + 2);       // s3 = gamma3 sqrt(337 (md + k + 2)): the range proof also covers the sign
    p.s1 = std::sqrt(double(p.s1sq));
    p.s2 = std::sqrt(double(p.s2sq));
    p.s3 = std::sqrt(double(p.s3sq));
    return p;
}

PublicParams setup(const Params& prm, const Seed& seed) {
    PublicParams pp{prm, seed, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}};
    const uint32_t id = uint32_t(prm.set);
    const uint32_t pid = id | prm.k << 8 | uint32_t(prm.sec128) << 16;
    auto xa = xof(seed, "A", id), xb = xof(seed, "B", id);
    pp.A = uniform_polys(xa, prm.n * prm.m, P);
    pp.B = uniform_polys(xb, prm.nB * prm.m, P);
    auto x1 = xof(seed, "A1", pid), x2 = xof(seed, "A2", pid), x3 = xof(seed, "Bm", pid);
    pp.A1 = uniform_polys(x1, prm.ncm * prm.m1, Q);
    pp.A2 = uniform_polys(x2, prm.ncm * prm.m2, Q);
    pp.Bm = uniform_polys(x3, Rows{prm.k}.total() * prm.m2, Q);
    pp.Ah = to_ntt(pp.A);
    pp.Bh = to_ntt(pp.B);
    pp.A1h = to_ntt(pp.A1);
    pp.A2h = to_ntt(pp.A2);
    pp.Bmh = to_ntt(pp.Bm);
    return pp;
}

void SecretKey::wipe() noexcept { detail::wipe(s); }

// Read every entry. The OR is 1 exactly when the key is binary and nonzero.
static bool valid_secret_bits(const SecretKey& sk) {
    uint8_t bits = 0;
    for (auto b : sk.s) bits |= b;
    return bits == 1;
}

static PolyVec secret_polys(const SecretKey& sk) {
    PolyVec s(sk.s.size() / D);
    for (std::size_t i = 0; i < sk.s.size(); i++) s[i / D][i % D] = sk.s[i];
    return s;
}

static std::vector<uint16_t> mod_p(PolyVec v) { // exact: inputs are integers of magnitude < q/2
    WipeOnExit clear(v);
    std::vector<uint16_t> out;
    out.reserve(v.size() * D);
    for (auto& p : v) for (auto c : p) { int64_t x = centered(c) % P; out.push_back(uint16_t(x < 0 ? x + P : x)); }
    return out;
}

KeyPair keygen(const PublicParams& pp, const Seed& rnd) {
    Shake128 x = xof(rnd, "keygen");
    SecretKey sk;
    sk.s.resize(pp.prm.m * D);
    do {
        for (auto& b : sk.s) b = uint8_t(x.uniform_mod(2));
    } while (!valid_secret_bits(sk));
    auto s = secret_polys(sk);
    WipeOnExit clear_s(s);
    auto pk = mod_p(matvec(pp.Ah, pp.prm.n, pp.prm.m, s.data()));
    return {std::move(sk), std::move(pk)};
}

bool valid_public_key(const PublicParams& pp, std::span<const uint16_t> pk) {
    if (pk.size() != pp.prm.n * D) return false;
    bool nonzero = false;
    for (auto c : pk) { if (c >= P) return false; nonzero |= c != 0; }
    return nonzero; // the zero key is A 0: anyone can sign for it
}

Seed ring_digest(const Ring& ring) {
    if (!ring.nd || ring.coeffs.size() % ring.nd) throw std::invalid_argument("ring is not a whole number of keys");
    for (std::size_t i = 0; i < ring.size(); i++) {
        const uint16_t* k = &ring.coeffs[i * ring.nd];
        if (std::any_of(k, k + ring.nd, [](uint16_t c) { return c >= P; }) || std::all_of(k, k + ring.nd, [](uint16_t c) { return c == 0; }))
            throw std::invalid_argument("ring holds an invalid public key (a coefficient >= p, or the zero key)");
    }
    std::vector<uint8_t> in = {'r', 'i', 'n', 'g'};
    Seed d;
    Shake128(in, ring.coeffs).squeeze(d);
    return d;
}

void set_signing_threads(unsigned n) {
    signing_threads = n <= 1 ? n : std::min(n, std::max(1u, std::thread::hardware_concurrency()));
}

Signature sign(const PublicParams& pp, const Ring& ring, const Seed& digest, std::size_t index, const SecretKey& sk,
               const std::vector<uint8_t>& msg, const Seed& rnd, SignStats* stats) {
    return detail::sign_with_prefix(pp, ring, digest, index, sk, msg, rnd, {}, stats).value();
}

std::optional<Signature> detail::sign_with_prefix(const PublicParams& pp, const Ring& ring, const Seed& digest,
                                                 std::size_t index, const SecretKey& sk, std::span<const uint8_t> msg,
                                                 const Seed& rnd, std::vector<uint8_t> prefix, SignStats* stats,
                                                 std::optional<unsigned> max_attempts, const std::atomic_bool* cancel) {
    const Params& P = pp.prm;
    const std::size_t k = P.k, m = P.m, m1 = P.m1, m2 = P.m2, N = P.N();
    if (ring.nd != P.n * D || ring.size() != N || index >= N) throw std::invalid_argument("ring does not match parameters");
    if (sk.s.size() != m * D || !valid_secret_bits(sk)) throw std::invalid_argument("invalid secret key");
    const Rows rw{k};

    PolyVec s = secret_polys(sk);
    WipeOnExit clear_s(s);
    Signature sig;
    sig.tag = mod_p(matvec(pp.Bh, P.nB, m, s.data()));
    const Transcript base = statement(pp, digest, sig.tag, msg);

    const unsigned threads = signing_threads;
    const gaussian::Width width1(P.s1sq), width2(P.s2sq), width3(P.s3sq);
    Shake128 rng = signing_rng(rnd, base.st, index, sk);

    Ctx C(pp);
    C.uq = lift_tag(sig.tag);
    const Poly one = const_poly(1);
    if (stats) stats->attempts = 0;
    for (unsigned completed = 0;; ++completed) {
        if (max_attempts == completed || (cancel && cancel->load())) return std::nullopt;
        if (stats) stats->attempts = completed + 1;
        Transcript tr = base;
        const bool neg = rng.uniform_mod(2);
        const uint32_t b = neg ? Q - 1 : 1;
        PolyVec x1(m1, Poly{}), xm(rw.msg(), Poly{});
        WipeOnExit clear_x1(x1), clear_xm(xm);
        for (std::size_t i = 0; i < m; i++) x1[i] = poly_scale(s[i], b);
        // Write every selector slot. The first k digits are base 8, the last is base 64.
        for (std::size_t i = 0; i <= k; i++) {
            const auto digit = i == k ? index % D : (index / (N >> (3 * (i + 1)))) % DT;
            for (std::size_t t = 0; t < (i == k ? D : DT); t++)
                x1[m + i][t] = b & selection_mask(t, digit);
        }
        xm[rw.sign()] = const_poly(b);

        std::vector<int64_t> s2v(m2 * D);
        WipeOnExit clear_s2v(s2v);
        for (auto& v : s2v) v = int64_t(rng.uniform_mod(3)) - 1;
        auto s2 = polys_of(s2v);
        WipeOnExit clear_s2(s2);
        PolyVec tA = matvec(pp.A1h, P.ncm, m1, x1.data());
        WipeOnExit clear_tA(tA);
        PolyVec A2s2 = matvec(pp.A2h, P.ncm, m2, s2.data());
        WipeOnExit clear_A2s2(A2s2);
        for (std::size_t i = 0; i < P.ncm; i++) add_to(tA[i], A2s2[i]);
        PolyVec Bs2 = matvec(pp.Bmh, rw.total(), m2, s2.data());
        WipeOnExit clear_Bs2(Bs2);

        // Range proof mask and commitment.
        // Reuse each mask buffer for the corresponding response.
        std::vector<int64_t> z3(RP);
        WipeOnExit clear_z3(z3);
        uint64_t full = gaussian::sample(rng, width3, z3);
        for (std::size_t t = 0; t < NY; t++) xm[rw.y(t)] = poly_of(&z3[t * D]);
        PolyVec tb_ty = {poly_add(Bs2[rw.sign()], xm[rw.sign()])};
        for (std::size_t t = 0; t < NY; t++) tb_ty.push_back(poly_add(Bs2[rw.y(t)], xm[rw.y(t)]));
        tr.absorb(10, tA);
        tr.absorb(11, tb_ty);
        C.draw_R(tr);
        std::vector<int64_t> e = centered_vec(x1);
        WipeOnExit clear_e(e);
        e.push_back(neg ? -1 : 1);
        std::vector<int64_t> vrp(RP);
        WipeOnExit clear_vrp(vrp);
        for (std::size_t j = 0; j < RP; j++) {
            const int8_t* row = &C.R[j * C.rcols];
            int64_t acc = 0;
            for (std::size_t c = 0; c < C.rcols; c++) acc += row[c] * e[c];
            vrp[j] = acc;
            z3[j] += acc;
        }
        // z3 shares the sign b with z1, so its rejection test is the joint one after c (below).
        {
            BitWriter bw;
            // Keep the trial response in one allocation until it has been absorbed.
            bw.out.reserve(RP * sizeof(int64_t));
            WipeOnExit clear_encoding(bw.out);
            bw.rice_vec(z3, rice_k(P.s3sq));
            tr.absorb(12, bw.out);
        }

        // Recursion (BLOOM Figs. 8-9): fold the ring, commit b * w_j level by level.
        PolyVec tw;
        C.phis.clear();
        if (k > 0) {
            C.draw_phi0(tr);
            auto T = fold_step_with_threads(C.phi0, ring.coeffs, ring.nd, threads); // columns of T_1, length D
            for (std::size_t j = 0; j < k; j++) {
                const std::size_t M = N >> (3 * (j + 1)); // columns of T_{j+1}
                // Read all M columns in order, retaining only column index % M.
                const auto selected = index % M;
                auto& w = xm[rw.w(j)];
                for (std::size_t col = 0; col < M; col++) {
                    const auto mask = selection_mask(col, selected);
                    for (std::size_t t = 0; t < D; t++) w[t] |= T[col * D + t] & mask;
                }
                w = poly_scale(w, b);
                tw.push_back(poly_add(Bs2[rw.w(j)], w));
                tr.absorb(uint8_t(20 + j), PolyVec{tw.back()});
                if (j + 1 < k) {
                    C.phis.push_back(C.draw_phis(tr, j + 1));
                    T = fold_step_with_threads(C.phis.back(), T, D, threads);
                }
            }
            C.Tk = std::move(T);
        }

        // Garbage for the Type-2 batch, then the batching challenges.
        PolyVec tg;
        for (std::size_t j = 0; j < NG; j++) {
            Poly& g = xm[rw.g(j)];
            for (auto& c : g) c = rng.uniform_mod(Q);
            g[0] = g[D / 2] = 0;
            tg.push_back(poly_add(Bs2[rw.g(j)], g));
        }
        tr.absorb(13, tg);
        C.draw_gamma(tr, ring, z3);
        {
            PolyVec HQ2, HL1;
            WipeOnExit clear_HQ2(HQ2), clear_HL1(HL1);
            C.hparts(x1, xm, one, HQ2, HL1);
            C.h.assign(NG, Poly{});
            for (std::size_t j = 0; j < NG; j++)
                C.h[j] = poly_add(poly_add(xm[rw.g(j)], HQ2[j]), poly_add(HL1[j], C.hk0(j)));
        }
        tr.absorb(14, C.h);
        C.draw_mu(tr);

        // Quadratic proof (LNP22 Fig. 6 with BLOOM's bimodal rejection on both z1 and z2).
        std::vector<int64_t> z1(m1 * D), z2(m2 * D);
        WipeOnExit clear_z1(z1), clear_z2(z2);
        full &= gaussian::sample(rng, width1, z1, threads);
        full &= gaussian::sample(rng, width2, z2, threads);
        auto y1 = polys_of(z1);
        WipeOnExit clear_y1(y1);
        auto y2 = polys_of(z2);
        WipeOnExit clear_y2(y2);
        PolyVec w = matvec(pp.A1h, P.ncm, m1, y1.data());
        WipeOnExit clear_w(w);
        PolyVec A2y2 = matvec(pp.A2h, P.ncm, m2, y2.data());
        WipeOnExit clear_A2y2(A2y2);
        for (std::size_t i = 0; i < P.ncm; i++) add_to(w[i], A2y2[i]);
        PolyVec By2 = matvec(pp.Bmh, rw.total(), m2, y2.data());
        WipeOnExit clear_By2(By2);
        PolyVec ym(rw.msg()), sy1(m1), sym(rw.msg());
        WipeOnExit clear_ym(ym), clear_sy1(sy1), clear_sym(sym);
        for (std::size_t i = 0; i < rw.msg(); i++) { ym[i] = poly_sub(Poly{}, By2[i]); sym[i] = poly_add(xm[i], ym[i]); }
        for (std::size_t i = 0; i < m1; i++) sy1[i] = poly_add(x1[i], y1[i]);
        Poly g0 = C.F(y1, ym, Poly{});
        WipeOnExit clear_g0(g0);
        Poly g1 = poly_sub(poly_sub(C.F(sy1, sym, one), g0), C.F(x1, xm, one)); // last term is 0 when honest
        WipeOnExit clear_g1(g1);
        const PolyVec tv = {poly_add(Bs2[rw.t()], g1), poly_add(g0, By2[rw.t()])};
        tr.absorb(15, w);
        tr.absorb(16, tv);
        Seed cseed;
        tr.challenge(5).squeeze(cseed);
        const Poly c = sample_challenge(cseed);

        std::vector<int64_t> cs1(m1 * D), cs2(m2 * D);
        WipeOnExit clear_cs1(cs1), clear_cs2(cs2);
        for (std::size_t i = 0; i < m1; i++) {
            Poly p = poly_mul(c, x1[i]);
            WipeOnExit clear_p(p);
            for (std::size_t t = 0; t < D; t++) { cs1[i * D + t] = centered(p[t]); z1[i * D + t] += cs1[i * D + t]; }
        }
        for (std::size_t i = 0; i < m2; i++) {
            Poly p = poly_mul(c, s2[i]);
            WipeOnExit clear_p(p);
            for (std::size_t t = 0; t < D; t++) { cs2[i * D + t] = centered(p[t]); z2[i * D + t] += cs2[i * D + t]; }
        }
        // z1 and z3 share a sign. Evaluate both trials before making one retry decision.
        const auto accepted = gaussian::accept(rng, gaussian::block(z1, cs1, width1),
                                               gaussian::block(z2, cs2, width2),
                                               gaussian::block(z3, vrp, width3));
        if (!(full & accepted)) continue;

        BitWriter bw{std::move(prefix)}; // Append proof bytes after the optional application header.
        bw.polys(tA);
        bw.polys(tb_ty);
        bw.rice_vec(z3, rice_k(P.s3sq));
        bw.polys(tw);
        bw.polys(tg);
        for (auto& p : C.h) for (std::size_t t = 0; t < D; t++) if (t != 0 && t != D / 2) bw.bits(p[t], 32);
        bw.polys(tv);
        for (auto v : cseed) bw.bits(v, 8);
        bw.rice_vec(z1, rice_k(P.s1sq));
        bw.rice_vec(z2, rice_k(P.s2sq));
        sig.proof = std::move(bw.out);
        return sig;
    }
}

bool verify(const PublicParams& pp, const Ring& ring, const Seed& digest, const std::vector<uint8_t>& msg,
            const Signature& sig) {
    return detail::verify_view(pp, ring, digest, msg, {sig.tag, sig.proof});
}

bool detail::verify_view(const PublicParams& pp, const Ring& ring, const Seed& digest,
                         std::span<const uint8_t> msg, SignatureView sig) {
    const Params& P = pp.prm;
    const std::size_t k = P.k, m1 = P.m1, m2 = P.m2, N = P.N();
    if (ring.nd != P.n * D || ring.size() != N || sig.tag.size() != P.nB * D) return false;
    for (auto c : sig.tag) if (c >= bloom::P) return false;
    const Rows rw{k};
    Ctx C(pp);
    C.uq = lift_tag(sig.tag);

    BitReader br{sig.proof};
    const PolyVec tA = br.polys(P.ncm), tb_ty = br.polys(1 + NY);
    const auto z3 = br.rice_vec(RP, rice_k(P.s3sq));
    const PolyVec tw = br.polys(k), tg = br.polys(NG);
    C.h.assign(NG, Poly{});
    for (auto& p : C.h) for (std::size_t t = 0; t < D; t++) if (t != 0 && t != D / 2) { p[t] = uint32_t(br.bits(32)); if (p[t] >= Q) br.ok = false; }
    const PolyVec tv = br.polys(2);
    Seed cseed;
    for (auto& v : cseed) v = uint8_t(br.bits(8));
    const auto z1 = br.rice_vec(m1 * D, rice_k(P.s1sq)), z2 = br.rice_vec(m2 * D, rice_k(P.s2sq));
    if (!br.ok || (br.pos + 7) / 8 != sig.proof.size()) return false;
    while (br.pos % 8) if (br.bit()) return false; // canonical padding

    if (norm2(z1) > 2 * m1 * D * P.s1sq) return false;                  // ||z1|| <= s1 sqrt(2 m1 d)
    if (norm2(z2) > 2 * m2 * D * P.s2sq) return false;                  // ||z2|| <= s2 sqrt(2 m2 d)
    if (TB2_DEN * norm2(z3) > TB2_NUM * RP * P.s3sq) return false;      // ||z3|| <= 1.64 sqrt(256) s3

    // Check proof encoding and bounds before reading a potentially large message.
    Transcript tr = statement(pp, digest, sig.tag, msg);
    tr.absorb(10, tA);
    tr.absorb(11, tb_ty);
    C.draw_R(tr);
    {
        BitWriter bw;
        bw.rice_vec(z3, rice_k(P.s3sq));
        tr.absorb(12, bw.out);
    }
    if (k > 0) {
        C.draw_phi0(tr);
        std::vector<uint16_t> T = fold_step(C.phi0, ring.coeffs, ring.nd);
        for (std::size_t j = 0; j < k; j++) {
            tr.absorb(uint8_t(20 + j), PolyVec{tw[j]});
            if (j + 1 < k) {
                C.phis.push_back(C.draw_phis(tr, j + 1));
                T = fold_step(C.phis.back(), T, D);
            }
        }
        C.Tk = std::move(T);
    }
    tr.absorb(13, tg);
    C.draw_gamma(tr, ring, z3);
    tr.absorb(14, C.h);
    C.draw_mu(tr);
    const Poly c = sample_challenge(cseed);

    // Masked openings of the BDLOP messages: c t_i - b_i z2 = c m_i - b_i y2.
    const PolyVec Z1 = polys_of(z1), Z2 = polys_of(z2);
    const PolyVec Bz2 = matvec(pp.Bmh, rw.total(), m2, Z2.data());
    PolyVec zm(rw.msg());
    auto open = [&](std::size_t row, const Poly& t) { return poly_sub(poly_mul(c, t), Bz2[row]); };
    zm[rw.sign()] = open(rw.sign(), tb_ty[0]);
    for (std::size_t t = 0; t < NY; t++) zm[rw.y(t)] = open(rw.y(t), tb_ty[1 + t]);
    for (std::size_t j = 0; j < k; j++) zm[rw.w(j)] = open(rw.w(j), tw[j]);
    for (std::size_t j = 0; j < NG; j++) zm[rw.g(j)] = open(rw.g(j), tg[j]);
    const Poly f = open(rw.t(), tv[0]);
    if (poly_sub(C.F(Z1, zm, c), f) != tv[1]) return false;

    PolyVec w = matvec(pp.A1h, P.ncm, m1, Z1.data());
    const PolyVec A2z2 = matvec(pp.A2h, P.ncm, m2, Z2.data());
    for (std::size_t i = 0; i < P.ncm; i++) w[i] = poly_sub(poly_add(w[i], A2z2[i]), poly_mul(c, tA[i]));
    tr.absorb(15, w);
    tr.absorb(16, tv);
    Seed check;
    tr.challenge(5).squeeze(check);
    return check == cseed;
}

} // namespace bloom
