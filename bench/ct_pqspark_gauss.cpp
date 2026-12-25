// Timing-leak test of the prover's sampler and rejection decision (include/pqspark/gauss.h), in the style of
// dudect (Reparaz, Balasch, Verbauwhede 2017): two classes of inputs, interleaved at random, cycle counts
// compared by Welch's t-test after dropping the slowest 5%. |t| above 4.5 is the usual sign of a leak.
// Usage: ct_pqspark_gauss [measurements per test = 2000000]
#include <x86intrin.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "bloom/shake.h"
#include "pqspark/gauss.h"

using namespace pqspark::gauss;

struct Rng {
    bloom::Shake256 sh;
    explicit Rng(uint8_t seed) : sh(std::span<const uint8_t>(&seed, 1)) {}
    void take(uint8_t* out, std::size_t n) { sh.squeeze({out, n}); }
    uint8_t byte() { uint8_t b; take(&b, 1); return b; }
    uint64_t uniform(uint64_t m) {
        const int Lb = std::bit_width(m - 1), nb = (Lb + 7) / 8;
        const uint64_t mask = Lb == 64 ? ~uint64_t(0) : (uint64_t(1) << Lb) - 1;
        for (;;) { uint8_t b[8] = {}; take(b, std::size_t(nb)); uint64_t v = 0; for (int i = 0; i < nb; i++) v |= uint64_t(b[i]) << (8 * i); v &= mask; if (v < m) return v; }
    }
};

static inline uint64_t cycles() { unsigned a; _mm_lfence(); const uint64_t t = __rdtscp(&a); _mm_lfence(); return t; }

static double welch(std::vector<double> t0, std::vector<double> t1) {
    std::vector<double> all(t0); all.insert(all.end(), t1.begin(), t1.end());
    std::nth_element(all.begin(), all.begin() + std::ptrdiff_t(all.size() * 95 / 100), all.end());
    const double cut = all[all.size() * 95 / 100];
    auto stats = [cut](const std::vector<double>& v, double& m, double& s2, double& n) {
        m = s2 = n = 0;
        for (double x : v) if (x <= cut) { n++; m += x; }
        m /= n;
        for (double x : v) if (x <= cut) s2 += (x - m) * (x - m);
        s2 /= (n - 1);
    };
    double m0, v0, n0, m1, v1, n1;
    stats(t0, m0, v0, n0); stats(t1, m1, v1, n1);
    std::printf("    class 0: %.0f cycles mean, class 1: %.0f cycles mean; ", m0, m1);
    return (m0 - m1) / std::sqrt(v0 / n0 + v1 / n1);
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::size_t(std::atol(argv[1])) : 2000000;
    Rng rng(7);
    volatile uint64_t sink = 0;
    int bad = 0;
    auto report = [&](const char* what, double t) { std::printf("|t| = %.2f  %s\n", std::fabs(t), what); bad += std::fabs(t) > 4.5; };

    { // exp_neg: t = 0 against t uniform in [0, 130)
        std::vector<Fx> in(n); std::vector<int> cls(n);
        for (std::size_t i = 0; i < n; i++) {
            cls[i] = rng.byte() & 1;
            in[i] = Fx{};
            if (cls[i]) { rng.take(reinterpret_cast<uint8_t*>(in[i].l), 24); in[i].l[3] = rng.uniform(130); }
        }
        std::vector<double> t0, t1;
        for (std::size_t i = 0; i < n; i++) {
            const uint64_t a = cycles();
            const Fx r = exp_neg(in[i]);
            const uint64_t b = cycles();
            sink = sink + r.l[0];
            (cls[i] ? t1 : t0).push_back(double(b - a));
        }
        report("exp_neg: t = 0 vs random t in [0, 130)", welch(t0, t1));
    }
    { // acceptance probability of the joint step: a zero block vector against random realistic blocks
        const Param p1 = make_param(28224 * 20000, 1), pb = make_param(147456, 25), pe = make_param(337 * 20000, 1);
        std::vector<std::array<Block, 3>> in(n); std::vector<int> cls(n);
        for (std::size_t i = 0; i < n; i++) {
            cls[i] = rng.byte() & 1;
            if (!cls[i]) in[i] = {{{0, 0, p1.invSigma2}, {0, 0, pb.invSigma2}, {0, 0, pe.invSigma2}}};
            else in[i] = {{{int64_t(rng.uniform(1ULL << 40)) - (1LL << 39), rng.uniform(1ULL << 30), p1.invSigma2},
                           {int64_t(rng.uniform(1ULL << 20)) - (1LL << 19), rng.uniform(1ULL << 12), pb.invSigma2},
                           {int64_t(rng.uniform(1ULL << 34)) - (1LL << 33), rng.uniform(1ULL << 22), pe.invSigma2}}};
        }
        std::vector<double> t0, t1;
        for (std::size_t i = 0; i < n; i++) {
            const uint64_t a = cycles();
            const Fx r = accept_prob(fx(LN_M3), in[i].data(), 3);
            const uint64_t b = cycles();
            sink = sink + r.l[0];
            (cls[i] ? t1 : t0).push_back(double(b - a));
        }
        report("accept_prob: zero vs random blocks", welch(t0, t1));
    }
    for (auto [N, Dn] : {std::pair<uint64_t, uint64_t>{147456, 25}, {28224 * 20000, 1}}) { // sampler: time against the output
        const Param P = make_param(N, Dn);
        const double sig = std::sqrt(double(N) / double(Dn));
        std::vector<double> t0, t1;
        for (std::size_t i = 0; i < n; i++) {
            const uint64_t a = cycles();
            const int64_t x = sample(rng, P);
            const uint64_t b = cycles();
            (std::fabs(double(x)) < 0.6745 * sig ? t0 : t1).push_back(double(b - a)); // two halves of the mass
        }
        char what[96];
        std::snprintf(what, sizeof what, "sample, sigma = %.1f: |x| below vs above the median", sig);
        report(what, welch(t0, t1));
    }
    std::printf(bad ? "possible leak\n" : "no leak detected\n");
    return bad;
}
