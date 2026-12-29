// Run bench_ring <k> in a fresh process to isolate peak memory (e.g. /usr/bin/time -l on macOS).
// CSV fields: key count, digest time in microseconds, digest in hex.
#include "bloom/lrs.h"

#include <chrono>
#include <cstdio>

int main(int argc, char** argv) {
    if (argc != 2 || argv[1][0] < '0' || argv[1][0] > '5' || argv[1][1]) {
        std::fprintf(stderr, "Usage: bench_ring k  (Set I, k = 0..5)\n");
        return 1;
    }

    const auto params = bloom::make_params(1, argv[1][0] - '0');
    const auto n = params.N(), width = params.n * bloom::D;
    bloom::Ring ring{width, std::vector<uint16_t>(n * width)};
    // Distinct synthetic public keys. Touch every page before starting the timer.
    for (std::size_t i = 0; i < n; ++i) {
        ring.coeffs[i * width] = uint16_t(1 + i % (bloom::P - 1));
        ring.coeffs[i * width + 1] = uint16_t(i / (bloom::P - 1));
    }

    const auto start = std::chrono::steady_clock::now();
    const auto digest = bloom::ring_digest(ring);
    const auto elapsed = std::chrono::steady_clock::now() - start;
    std::printf("%zu,%.1f,", n, std::chrono::duration<double, std::micro>(elapsed).count());
    for (auto b : digest) std::printf("%02x", unsigned(b));
    std::puts("");
}
