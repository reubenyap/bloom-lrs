// PQ Spark prover's sampler and rejection decision (include/pqspark/gauss.h): bit-exact against the reference
// emulation in tools/gen_pqspark_gauss.py (tests/vectors/gauss.txt), and the sampler's output against D_{Z,sigma}.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "bloom/shake.h"
#include "pqspark/gauss.h"

using namespace pqspark::gauss;

#define CHECK(x) do { if (!(x)) { std::fprintf(stderr, "FAILED %s:%d: %s\n", __FILE__, __LINE__, #x); std::exit(1); } } while (0)

struct Rng { // same interface as the prover's SHAKE256 stream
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

static Fx from_hex(const std::string& h) {
    Fx r{};
    for (std::size_t i = 0; i < h.size(); i++) {
        const std::size_t bit = 4 * (h.size() - 1 - i);
        const char c = h[i];
        const uint64_t d = uint64_t(c <= '9' ? c - '0' : c - 'a' + 10);
        r.l[bit / 64] |= d << (bit % 64);
    }
    return r;
}
static bool same(const Fx& a, const Fx& b) { for (int i = 0; i < 4; i++) if (a.l[i] != b.l[i]) return false; return true; }

// Chi-square of n samples against D_{Z,sigma}, values grouped in cells of equal probability around the centre.
static void check_distribution(uint64_t N, uint64_t Dn, uint8_t seed, std::size_t n) {
    const Param P = make_param(N, Dn);
    const double s2 = double(N) / double(Dn), sig = std::sqrt(s2);
    Rng rng(seed);
    const long R = long(14 * sig);
    std::vector<double> pmf(2 * R + 1);
    double tot = 0;
    for (long x = -R; x <= R; x++) tot += pmf[std::size_t(x + R)] = std::exp(-double(x) * double(x) / (2 * s2));
    std::vector<long> cnt(2 * R + 1, 0);
    double mean = 0, var = 0;
    for (std::size_t i = 0; i < n; i++) {
        const int64_t x = sample(rng, P);
        CHECK(x >= -R && x <= R);
        cnt[std::size_t(x + R)]++;
        mean += double(x); var += double(x) * double(x);
    }
    mean /= double(n); var = var / double(n) - mean * mean;
    // cells of about 1/64 of the mass each
    double chi = 0, ecell = 0, ocell = 0, acc = 0;
    int cells = 0;
    for (std::size_t i = 0; i < pmf.size(); i++) {
        ecell += pmf[i] / tot * double(n); ocell += double(cnt[i]); acc += pmf[i] / tot;
        if (acc >= 1.0 / 64 || i + 1 == pmf.size()) { chi += (ocell - ecell) * (ocell - ecell) / ecell; cells++; ecell = ocell = acc = 0; }
    }
    // 64 cells: chi-square with about 63 degrees of freedom; 110 is beyond the 0.9998 quantile
    std::printf("sigma^2 = %llu/%llu (k = %llu): mean %.3f sigma, variance %.4f sigma^2, chi-square %.1f over %d cells\n",
                (unsigned long long)N, (unsigned long long)Dn, (unsigned long long)P.k, mean / sig, var / s2, chi, cells);
    CHECK(std::fabs(mean / sig) < 5 / std::sqrt(double(n)));
    CHECK(std::fabs(var / s2 - 1) < 8 / std::sqrt(double(n)));
    CHECK(chi < 110);
}

int main() {
    std::ifstream f(std::string(PQSPARK_VECTOR_DIR) + "/gauss.txt");
    CHECK(f.good());
    unsigned ne = 0, nr = 0;
    for (std::string line; std::getline(f, line);) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ls(line);
        std::string kind;
        ls >> kind;
        if (kind == "exp") {
            std::string t, r;
            ls >> t >> r;
            CHECK(same(exp_neg(from_hex(t)), from_hex(r)));
            ne++;
        } else {
            std::string name, r;
            int nb;
            ls >> name >> nb;
            Block b[3];
            for (int i = 0; i < nb; i++) {
                long long dot; unsigned long long vv, N, Dn;
                ls >> dot >> vv >> N >> Dn;
                b[i] = {dot, vv, make_param(N, Dn).invSigma2};
            }
            ls >> r;
            CHECK(same(accept_prob(fx(name == "M3" ? LN_M3 : LN_M2), b, nb), from_hex(r)));
            nr++;
        }
    }
    CHECK(ne >= 30 && nr >= 40);
    std::printf("%u exp and %u acceptance-probability vectors match the reference\n", ne, nr);
    check_distribution(147456, 25, 1, 2000000);        // sigma_b = 76.8
    check_distribution(337 * 9000, 1, 2, 2000000);     // a sigma_e (about 1,742)
    check_distribution(28224 * 64 * 30, 1, 3, 2000000); // a sigma_2 (about 7,361)
    std::puts("gauss tests passed");
}
