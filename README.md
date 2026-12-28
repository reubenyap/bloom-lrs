# bloom-lrs

A portable C++20 implementation and benchmark suite for the BLOOM-based lattice linkable ring signature
("Linkable Ring Signatures from BLOOM Using the Falafl Model"), built to assess it for Firo.

Status: complete sign / verify / link for parameter sets 0, I and II at both proof-system security levels,
with correctness tests. Research code: not constant time, not audited.

## Wallet and node demo

Run `sh tests/installed.sh` from the repository root for an end-to-end check. It installs
the library, moves the installation, and builds two independent C++ projects. The wallet
restores test keys and signs binary messages. The node verifies the signatures without
the keys and returns a linkability tag only on success.

See [the walkthrough and file formats](examples/README.md) and the
[application header](include/bloom/application.h). This experimental profile uses
512 keys and unencrypted test backups. Never use it for real funds.

## Build, test, benchmark

```sh
cmake -S . -B build -DBLOOM_LRS_BUILD_BENCHMARKS=ON
cmake --build build -j
ctest --test-dir build                 # or ./build/test_lrs 3 for rings up to 32,768 keys
./build/bench_lrs 5 1 0 20 1           # max k, set, sec128, runs, fold threads; CSV on stdout
./build/bench_kernels 21               # fold kernel alone, single- and multi-threaded
```

The CMake build requires CMake 3.22+, system threads, and GCC or Clang with C++20 and
`unsigned __int128` support. Benchmarks are opt-in. The application API defaults to on
when `getentropy()` is available. The demos target macOS and Linux.
The Spark baseline (Grootle and Chaum proofs from a pinned Firo commit) is under `baseline/firo/`.

## Low-level research API

```cpp
#include "bloom/lrs.h"
auto pp   = bloom::setup(bloom::make_params(/*set*/ 1, /*k*/ 4), seed);  // N = 64 * 8^k keys
auto kp   = bloom::keygen(pp, rnd);                                     // Set I: pk 256 B, sk 1,024 B unpacked
auto dg   = bloom::ring_digest(ring);                                   // once per ring
auto sig  = bloom::sign(pp, ring, dg, my_index, kp.sk, msg, rnd);
bool ok   = bloom::verify(pp, ring, dg, msg, sig);
bool same = bloom::link(sig, other);                                    // tag (key image) equality
```

Set I has 1,024 secret bits. The current vector stores one byte per bit. A packed key would use
128 bytes, but this API has no packed key import or export function.

## Protocol layout

Fiat-Shamir transcript order (SHAKE128 hash chain, each item absorbed once):

1. statement: parameters, setup seed, ring digest, tag u = B s mod p, message
2. tA (Ajtai part: b s, b u_i, b v_{k+1}), t_b (sign b), t_y (range-proof mask, 4 polys) -> R in Bin_1^{256 x (m1 d + 1)}
3. z3 = y3 + R (b s1, b) after bimodal rejection -> recursion challenges phi_1
4. for each level j: t_j (commits b w_j) -> phi_{j+1}  (BLOOM Figs. 8-9)
5. t_g (4 garbage polys) -> Type-2 batching challenges (8 rows)
6. h_1..h_4 (trace trick, LNP22 Sec. 4.4) -> mu (Type-1 batching)
7. w, t, v (LNP22 Fig. 6 quadratic proof) -> challenge c
8. z1 = y1 + c b s1, z2 = y2 + c s2, both with bimodal rejection (BLOOM Fig. 3)

On any rejection the prover restarts with a fresh sign b, as the bimodal analysis requires.

## Where this differs from the papers

- **Recursion mod p.** The ring relation T v = A s holds mod p, so every recursion challenge and folded matrix
  is mod p (stored as uint16) and each membership check is multiplied by q2 to become a relation mod q.
  BLOOM writes these over Z_q; since q1 = p, the knowledge error per level is the same 1/p.
- **Rejection order.** z3 and its rejection come before the recursion challenges, so a rejected z3 does not
  repeat the linear-in-N fold. R is still drawn after the commitment to s1, and z3's well-formedness is
  proven in the later Type-2 batch.
- **Tag as a Type-1 relation.** q2 (B s' - u b) = 0 is proven over R_q directly (batched with mu) rather than
  coefficient by coefficient in the Type-2 batch. Equivalent, fewer ring products.
- **Sign in the range proof.** The binary proof covers (b + 1)/2, so the projection R also covers b's constant
  coefficient; s3 uses ||e|| = sqrt(md + k + 2) instead of sqrt(md + k + 1).
- **l = 8,** per the LRS draft's footnote (BLOOM's l = 16 conflicts with l d~ <= d).
- **No commitment compression** (BLOOM's 13.1 KB applies LNP22 App. A; deferred). Sizes match the
  uncompressed formula of BLOOM.pdf Sec. 6 minus about 1 bit per Gaussian coefficient, because z1, z2, z3 are
  Golomb-Rice coded instead of the "2.57 + ceil(log s)" bound.
- **Ring digest.** The ring is bound into the transcript through a digest the caller computes once per ring
  (hashing 512 MB per signature at N = 2^21 would dominate everything else).

## Known shortcuts (benchmark-grade, not production)

- Gaussian sampling rounds a Box-Muller sample; not constant time and only statistically close to D_s.
- The challenge-norm test uses doubles (`-ffp-contract=off` keeps it identical across CPUs).
- Rejection sampling and all arithmetic branch on secrets.
