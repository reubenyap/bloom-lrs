// End-to-end LRS benchmark. Prints CSV: name,param,runs,median_us,p90_us,mean_us
// Usage: bench_lrs [max_k=3] [set=1] [sec128=0] [runs=20] [threads=1]
// Rings hold uniform pseudo-random public keys plus the signer's real key (verification never sees secrets).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <numeric>

#include "bloom/lrs.h"
#include "bloom/shake.h"

using namespace bloom;

static void report(const char* name, const char* param, std::vector<double> us) {
    const double mean = std::accumulate(us.begin(), us.end(), 0.0) / double(us.size());
    std::sort(us.begin(), us.end());
    std::printf("%s,%s,%zu,%.1f,%.1f,%.1f\n", name, param, us.size(), us[us.size() / 2], us[us.size() * 9 / 10], mean);
    std::fflush(stdout);
}

static double time_us(const std::function<void()>& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
}

int main(int argc, char** argv) {
    const unsigned max_k = argc > 1 ? unsigned(std::atoi(argv[1])) : 3;
    const int set = argc > 2 ? std::atoi(argv[2]) : 1;
    const bool sec128 = argc > 3 && std::atoi(argv[3]);
    const int runs = argc > 4 ? std::atoi(argv[4]) : 20;
    const unsigned threads = argc > 5 ? std::max(1, std::atoi(argv[5])) : 1;
    set_signing_threads(threads);
    set_fold_threads(threads);
    std::puts("name,param,runs,median_us,p90_us,mean_us");
    for (unsigned k = 0; k <= max_k; k++) {
        const PublicParams pp = setup(make_params(set, k, sec128), Seed{1});
        const std::size_t N = pp.prm.N(), nd = pp.prm.n * D, index = N / 2;
        const KeyPair kp = keygen(pp, Seed{2});
        Ring ring{nd, std::vector<uint16_t>(N * nd)};
        const uint8_t in[] = {'b', 'e', 'n', 'c', 'h'};
        Shake128 x(in);
        for (auto& c : ring.coeffs) c = uint16_t(x.uniform_mod(P));
        std::copy(kp.pk.begin(), kp.pk.end(), ring.coeffs.begin() + index * nd);

        char param[96];
        std::snprintf(param, sizeof param, "set=%d k=%u N=%zu sec128=%d threads=%u", set, k, N, sec128, threads);
        Seed dg;
        report("ring_digest", param, {time_us([&] { dg = ring_digest(ring); })});

        const std::vector<uint8_t> msg = {'m', 's', 'g'};
        std::vector<double> ts, tv, att;
        Signature sig;
        for (int r = 0; r < runs; r++) {
            Seed rnd{3, uint8_t(r), uint8_t(r >> 8)};
            SignStats st;
            ts.push_back(time_us([&] { sig = sign(pp, ring, dg, index, kp.sk, msg, rnd, &st); }));
            att.push_back(st.attempts);
            bool ok = false;
            tv.push_back(time_us([&] { ok = verify(pp, ring, dg, msg, sig); }));
            if (!ok) { std::fprintf(stderr, "verification failed at %s\n", param); return 1; }
        }
        report("lrs_sign", param, ts);
        report("lrs_verify", param, tv);
        std::printf("size,%s,sig_bytes=%zu proof_bytes=%zu tag_bytes=%zu pk_bytes=%zu mean_attempts=%.2f\n", param,
                    sig.size(), sig.proof.size(), sig.tag.size() * 2, nd * 2,
                    std::accumulate(att.begin(), att.end(), 0.0) / runs);
    }
}
