// Micro-benchmarks for the arithmetic kernels. Prints CSV: name,param,runs,median_us,p90_us
// Usage: bench_kernels [max_log2_N]   (default 21, i.e. N = 2,097,152; 24 needs ~4 GB RAM)
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <thread>

#include "bloom/arith.h"
#include "bloom/shake.h"

using namespace bloom;

static volatile uint32_t sink; // keeps results observable so calls are not optimised away

static void bench(const char* name, const char* param, int runs, const std::function<uint32_t()>& f) {
    std::vector<double> us;
    for (int i = 0; i < runs + 2; i++) {
        auto t0 = std::chrono::steady_clock::now();
        sink = f();
        auto t1 = std::chrono::steady_clock::now();
        if (i >= 2) us.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count()); // 2 warm-ups
    }
    std::sort(us.begin(), us.end());
    std::printf("%s,%s,%d,%.3f,%.3f\n", name, param, runs, us[us.size() / 2], us[us.size() * 9 / 10]);
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    const int max_log = argc > 1 ? std::atoi(argv[1]) : 21;
    const uint8_t seed[] = {'b', 'e', 'n', 'c', 'h'};
    Shake128 x(seed);
    std::puts("name,param,runs,median_us,p90_us");

    Poly a, b;
    for (std::size_t i = 0; i < D; i++) { a[i] = x.uniform_mod(Q); b[i] = x.uniform_mod(Q); }
    bench("poly_mul_q", "d=64", 10000, [&] { return poly_mul(a, b)[0]; });

    std::vector<uint8_t> buf(1024);
    bench("shake128_squeeze", "1KiB", 10000, [&] { x.squeeze(buf); return uint32_t(buf[0]); });

    // fold_step: the first recursion level for Set I (nd = 128), N = 2^(3k+6): 8 challenge rows.
    // sigs=8 folds 64 rows over the ring read once (8 signatures on the same ring).
    const unsigned hw = std::thread::hardware_concurrency();
    for (int k = 0; 3 * k + 6 <= max_log; k++) {
        const std::size_t n = std::size_t(1) << (3 * k + 6);
        std::vector<uint16_t> ring(n * 128), phi(64 * 128);
        for (auto& v : ring) v = uint16_t(x.uniform_mod(P));
        for (auto& v : phi) v = uint16_t(x.uniform_mod(P));
        const int runs = n >= (1u << 18) ? 10 : 100;
        for (unsigned th : {1u, hw}) {
            set_fold_threads(th);
            char param[64];
            std::snprintf(param, sizeof param, "k=%d N=%zu sigs=1 threads=%u", k, n, th);
            bench("fold_step", param, runs, [&] { return fold_step({phi.data(), 8 * 128}, ring, 128)[0]; });
            std::snprintf(param, sizeof param, "k=%d N=%zu sigs=8 threads=%u", k, n, th);
            bench("fold", param, runs, [&] { return fold(phi, 64, ring, 128)[0]; });
            if (hw == 1) break;
        }
        set_fold_threads(1);
    }
}
