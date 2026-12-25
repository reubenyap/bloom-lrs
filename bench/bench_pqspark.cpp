// PQ Spark transaction proof benchmark. Prints CSV: name,param,runs,median_us,p90_us,mean_us
// Usage: bench_pqspark [runs=10] [fold_threads=1] [shapes="0-1 1-2 2-2 4-2 8-2"] [distinct_sets=0]
// Every input spends a coin of one full anonymity set of 2^15 coins (or one set per input with distinct_sets=1;
// inputs on the same set share its fold). Key expansion per shape is timed apart, since a node caches it.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>

#include "bloom/shake.h"
#include "pqspark/tx.h"

using namespace pqspark;

static double time_us(const std::function<void()>& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
}
static void report(const char* name, const char* param, std::vector<double> us) {
    const double mean = std::accumulate(us.begin(), us.end(), 0.0) / double(us.size());
    std::sort(us.begin(), us.end());
    std::printf("%s,%s,%zu,%.1f,%.1f,%.1f\n", name, param, us.size(), us[us.size() / 2], us[us.size() * 9 / 10], mean);
    std::fflush(stdout);
}
static Bits rbits(bloom::Shake128& x) { Bits b; uint8_t buf[D]; x.squeeze(buf); for (std::size_t i = 0; i < D; i++) b[i] = buf[i] & 1; return b; }
template <std::size_t n> static std::array<Bits, n> rvec(bloom::Shake128& x) { std::array<Bits, n> v; for (auto& b : v) b = rbits(x); return v; }

int main(int argc, char** argv) {
    const int runs = argc > 1 ? std::atoi(argv[1]) : 10;
    const unsigned threads = argc > 2 ? unsigned(std::atoi(argv[2])) : 1;
    const std::string shapes = argc > 3 ? argv[3] : "0-1 1-2 2-2 4-2 8-2";
    const bool distinct = argc > 4 && std::atoi(argv[4]);
    bloom::set_fold_threads(threads);
    std::puts("name,param,runs,median_us,p90_us,mean_us");

    const uint8_t seed[] = {'b', 'e', 'n', 'c', 'h'};
    bloom::Shake128 x(seed);
    const SpendKey key{rvec<NS>(x), rvec<NNK>(x)};
    // Sets: ours are the first MAX_IN coins (value 1000 each), the rest are random columns.
    std::vector<CoinSecret> secrets;
    std::vector<std::unique_ptr<AnonSet>> sets;
    std::vector<std::vector<Coin>> coins(distinct ? MAX_IN : 1);
    for (auto& cs : coins) {
        for (std::size_t i = 0; i < MAX_IN; i++) {
            secrets.push_back(CoinSecret{rvec<NDELTA>(x), rvec<NR>(x), 1000});
            cs.push_back(make_coin(key, secrets.back()));
        }
        while (cs.size() < N) {
            Coin c;
            for (auto* part : {&c.P, &c.C}) for (auto& f : *part) for (auto& v : f) v = uint16_t(x.uniform_mod(P));
            cs.push_back(c);
        }
        sets.emplace_back();
        const double t = time_us([&] { sets.back() = std::make_unique<AnonSet>(build_set(uint32_t(sets.size()), cs)); });
        if (sets.size() == 1) report("build_set", "N=32768 (H_c and digest for every coin)", {t});
    }

    std::istringstream ss(shapes);
    for (std::string sh; ss >> sh;) {
        const std::size_t n = std::size_t(std::atoi(sh.c_str())), m = std::size_t(std::atoi(sh.c_str() + sh.find('-') + 1));
        char param[96];
        std::snprintf(param, sizeof param, "in=%zu out=%zu sets=%zu threads=%u", n, m, n ? (distinct ? n : 1) : 0, threads);
        report("expand_keys", param, {time_us([&] { warm_keys(n, m); })});
        TxStatement st;
        TxWitness w;
        w.key = key;
        int64_t a = 0;
        for (std::size_t i = 0; i < n; i++) {
            const std::size_t si = distinct ? i : 0;
            st.sets.push_back(sets[si].get());
            st.nfs.push_back(nullifier(hash_c(coins[si][i]), key.nk));
            w.ins.push_back({i, secrets[si * MAX_IN + i]});
            a += 1000;
        }
        for (std::size_t o = 0; o < m; o++) {
            TxWitness::Out out{uint64_t(300 + o), rvec<NR>(x)};
            st.outs.push_back(make_coin(SpendKey{}, CoinSecret{{}, out.r, out.v}).C);
            w.outs.push_back(out);
            a -= int64_t(out.v);
        }
        st.a_negative = a < 0;
        st.a_abs = uint64_t(a < 0 ? -a : a);
        std::vector<double> tp, tv, pa;
        std::vector<uint8_t> proof;
        double att = 0, un = 0, un2 = 0, unmax = 0;
        uint64_t hh[4] = {}, rl = 0, rn = 0;
        for (int r = 0; r < runs; r++) {
            ProveStats ps;
            tp.push_back(time_us([&] { proof = prove(st, w, Hash{uint8_t(r), uint8_t(r >> 8), 1}, &ps); }));
            pa.push_back(tp.back() / ps.attempts);
            att += ps.attempts;
            un += double(ps.unpadded); un2 += double(ps.unpadded) * double(ps.unpadded); unmax = std::max(unmax, double(ps.unpadded));
            for (int i = 0; i < 4; i++) hh[i] += ps.hint_abs[i];
            rl += ps.rej_len; rn += ps.rej_norm;
            bool ok = false;
            tv.push_back(time_us([&] { ok = verify(st, proof); }));
            if (!ok) { std::fprintf(stderr, "verification failed at %s\n", param); return 1; }
        }
        report("tx_prove", param, tp);
        report("tx_prove_per_attempt", param, pa);
        report("tx_verify", param, tv);
        const double hs = double(hh[0] + hh[1] + hh[2] + hh[3]), mu = un / runs;
        std::printf("size,%s,proof_bytes=%zu unpadded_mean=%.0f unpadded_sd=%.1f unpadded_max=%.0f mean_attempts=%.2f rej_len=%llu rej_norm=%llu "
                    "hint_0=%.4f hint_1=%.4f hint_2=%.4f hint_3plus=%.6f\n",
                    param, proof.size(), mu, std::sqrt(std::max(0.0, un2 / runs - mu * mu)), unmax, att / runs, (unsigned long long)rl,
                    (unsigned long long)rn, hh[0] / hs, hh[1] / hs, hh[2] / hs, hh[3] / hs);
    }
}
