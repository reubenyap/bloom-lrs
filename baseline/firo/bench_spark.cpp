// Spark baseline: Grootle (n = 8, m = k + 2, so N = 8^m = 2^(3k+6), the same ring sizes as BLOOM)
// plus the Chaum v2 tag proof for one input. Built inside a Firo checkout by build.sh.
// Prints CSV: name,param,runs,median_us,p90_us   and   size,param,bytes
// Usage: bench_spark [max_m=7 | min_m-max_m] [batch sizes... = 8]   e.g. bench_spark 5 1 8 32 128,  bench_spark 7-7 1 1024
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <thread>

#include "libspark/chaum.h"
#include "libspark/grootle.h"
#include "logging.h"
#include "streams.h"
#include "version.h"

using namespace spark;

// Firo's logger lives in bitcoin_util, which needs bls-dash; libspark only logs on failure paths.
int LogPrintfCompat(const std::string& str, SourceLocation&&) { std::fputs(str.c_str(), stderr); return 0; }

static void bench(const char* name, const char* param, int runs, const std::function<bool()>& f) {
    std::vector<double> us;
    for (int i = 0; i < runs + 1; i++) {
        auto t0 = std::chrono::steady_clock::now();
        if (!f()) { std::fprintf(stderr, "%s %s: check failed\n", name, param); std::exit(1); }
        auto t1 = std::chrono::steady_clock::now();
        if (i >= 1) us.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count()); // 1 warm-up
    }
    std::sort(us.begin(), us.end());
    std::printf("%s,%s,%d,%.3f,%.3f\n", name, param, runs, us[us.size() / 2], us[us.size() * 9 / 10]);
    std::fflush(stdout);
}

template <typename T> static std::size_t ser_size(const T& x) {
    CDataStream s(SER_NETWORK, PROTOCOL_VERSION);
    s << x;
    return s.size();
}

static GroupElement rnd() { GroupElement g; g.randomize(); return g; }
static Scalar rnds() { Scalar s; s.randomize(); return s; }

int main(int argc, char** argv) {
    std::size_t n = 8, min_m = 2, max_m = 7; // m = 7: N = 2,097,152
    if (argc > 1 && std::sscanf(argv[1], "%zu-%zu", &min_m, &max_m) < 2) { max_m = min_m; min_m = 2; }
    std::vector<std::size_t> batches; // proofs verified together over one set; Spark's batch cost is mostly fixed
    for (int i = 2; i < argc; i++) batches.push_back(std::atoi(argv[i]));
    if (batches.empty()) batches = {8};
    const std::size_t batch = *std::max_element(batches.begin(), batches.end());
    std::puts("name,param,runs,median_us,p90_us");

    for (std::size_t m = min_m; m <= max_m; m++) {
        std::size_t N = 1;
        for (std::size_t i = 0; i < m; i++) N *= n;
        GroupElement H = rnd();
        std::vector<GroupElement> Gi(n * m), Hi(n * m);
        for (auto& g : Gi) g = rnd();
        for (auto& g : Hi) g = rnd();
        // Distinct set members cheaply: an arithmetic progression of points (multi-exp cost does not depend on structure).
        std::vector<GroupElement> S(N), V(N);
        GroupElement dS = rnd(), dV = rnd(), accS = rnd(), accV = rnd();
        for (std::size_t i = 0; i < N; i++) { S[i] = accS; V[i] = accV; accS += dS; accV += dV; }

        // `batch` spenders at different indices, each with its own offsets S1 = S[l] - H*s, V1 = V[l] - H*v.
        // ponytail: past 128, spender j repeats spender j % 128 (statement and proof). Batch verification draws fresh
        // weights per proof and its cost does not depend on the values, so this times the same work without proving
        // thousands of proofs (hours at 2,097,152 keys). Distinct proofs for every j if that assumption is ever in doubt.
        const std::size_t distinct = std::min<std::size_t>(batch, 128);
        std::vector<std::size_t> idx(batch);
        std::vector<Scalar> s(batch), v(batch);
        std::vector<GroupElement> S1(batch), V1(batch);
        std::vector<std::vector<unsigned char>> roots(batch, std::vector<unsigned char>(32, 7));
        std::vector<std::size_t> sizes(batch, N);
        for (std::size_t j = 0; j < distinct; j++) {
            idx[j] = (j * 7919 + 13) % N;
            s[j] = rnds(); v[j] = rnds();
            S1[j] = S[idx[j]] + (H * s[j]).inverse();
            V1[j] = V[idx[j]] + (H * v[j]).inverse();
        }

        Grootle grootle(H, Gi, Hi, n, m);
        std::vector<GrootleProof> proofs(batch);
        // Untimed setup, so proofs are made on half the cores (leaves the machine usable; proofs[0] first, so any lazy
        // library init happens on one thread).
        // Every proof is checked by the timed verification below, so a bad one would stop the run.
        grootle.prove(idx[0], s[0], S, S1[0], v[0], V, V1[0], roots[0], proofs[0]);
        std::vector<std::thread> pool;
        const std::size_t T = std::max(1u, std::thread::hardware_concurrency() / 2);
        for (std::size_t t = 0; t < T; t++)
            pool.emplace_back([&, t] { for (std::size_t j = 1 + t; j < distinct; j += T) grootle.prove(idx[j], s[j], S, S1[j], v[j], V, V1[j], roots[j], proofs[j]); });
        for (auto& th : pool) th.join();
        for (std::size_t j = distinct; j < batch; j++) {
            const std::size_t i = j % distinct;
            idx[j] = idx[i]; s[j] = s[i]; v[j] = v[i]; S1[j] = S1[i]; V1[j] = V1[i]; proofs[j] = proofs[i];
        }

        char p[64];
        std::snprintf(p, sizeof p, "k=%zu N=%zu", m - 2, N);
        const int runs = N > (1u << 18) ? 5 : 20; // 5 runs only at 2,097,152 keys, where one verification takes minutes
        bench("grootle_prove", p, runs, [&] { GrootleProof pr; grootle.prove(idx[0], s[0], S, S1[0], v[0], V, V1[0], roots[0], pr); return true; });
        bench("grootle_verify", p, runs, [&] { return grootle.verify(S, S1[0], V, V1[0], roots[0], N, proofs[0]); });
        for (std::size_t b : batches) {
            std::snprintf(p, sizeof p, "k=%zu N=%zu sigs=%zu", m - 2, N, b);
            const std::vector<GroupElement> s1(S1.begin(), S1.begin() + b), v1(V1.begin(), V1.begin() + b);
            const std::vector<std::vector<unsigned char>> rt(roots.begin(), roots.begin() + b);
            const std::vector<std::size_t> sz(sizes.begin(), sizes.begin() + b);
            const std::vector<GrootleProof> pr(proofs.begin(), proofs.begin() + b);
            bench("grootle_verify_batch", p, runs, [&] { return grootle.verify(S, s1, V, v1, rt, sz, pr); });
        }
        std::snprintf(p, sizeof p, "k=%zu N=%zu", m - 2, N);
        std::printf("size,%s,grootle_proof_bytes=%zu\n", p, ser_size(proofs[0]));
    }

    // Chaum v2 tag proof, one input (independent of N).
    GroupElement F = rnd(), G = rnd(), H = rnd(), U = rnd();
    Scalar mu = rnds();
    std::vector<Scalar> x{rnds()}, y{rnds()}, z{rnds()};
    std::vector<GroupElement> S{F * x[0] + G * y[0] + H * z[0]};
    std::vector<GroupElement> T{(U + G * y[0].negate()) * x[0].inverse()};
    ChaumV2Context ctx;
    Chaum chaum(F, G, H, U);
    ChaumProofV2 proof;
    chaum.prove_v2(mu, ctx, x, y, z, S, T, proof);
    bench("chaum_v2_prove", "inputs=1", 200, [&] { ChaumProofV2 pr; chaum.prove_v2(mu, ctx, x, y, z, S, T, pr); return true; });
    bench("chaum_v2_verify", "inputs=1", 200, [&] { return chaum.verify_v2(mu, ctx, S, T, proof); });
    std::printf("size,inputs=1,chaum_v2_proof_bytes=%zu\n", ser_size(proof));
}
