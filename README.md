# bloom-lrs

A portable C++20 implementation and benchmark suite for the BLOOM-based lattice linkable ring signature
("Linkable Ring Signatures from BLOOM Using the Falafl Model"), built to assess it for Firo.

Status: complete sign / verify / link for parameter sets 0, I and II at both proof-system security levels,
with correctness tests. Research code: not constant time, not audited.

## Build, test, benchmark

```sh
cmake -S . -B build
cmake --build build -j
ctest --test-dir build                 # or ./build/test_lrs 3 for rings up to 32,768 keys
./build/bench_lrs 5 1 0 20 1           # max k, set, sec128, runs, fold threads; CSV on stdout
./build/bench_kernels 21               # fold kernel alone, single- and multi-threaded
```

No dependencies beyond a C++20 compiler (GCC or Clang; uses `unsigned __int128`). The Spark baseline
(Grootle and Chaum proofs from a pinned Firo commit) is under `baseline/firo/`.

## API

```cpp
#include "bloom/lrs.h"
auto pp   = bloom::setup(bloom::make_params(/*set*/ 1, /*k*/ 4), seed);  // N = 64 * 8^k keys
auto kp   = bloom::keygen(pp, rnd);                                     // Set I: pk 256 B, sk 128 B
auto dg   = bloom::ring_digest(ring);                                   // once per ring
auto sig  = bloom::sign(pp, ring, dg, my_index, kp.sk, msg, rnd);
bool ok   = bloom::verify(pp, ring, dg, msg, sig);
bool same = bloom::link(sig, other);                                    // tag (key image) equality
```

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

## PQ Spark transaction proof

`include/pqspark/tx.h` and `src/pqspark.cpp` implement the transaction proof of the PQ Spark design on top of this
library's kernels: one BLOOM/LNP22 proof for all inputs (membership in a set of 2^15 coins with 12-polynomial
columns, rounded Module-LWR nullifier with committed c*), all outputs and the balance, at the per-shape modulus
q = p q2 just below 2^32, 2^34, 2^36 or 2^37. It covers 0 to 8 inputs and 1 to 16 outputs.

```sh
ctest --test-dir build                       # test_pqspark: mint, 1-2, 2-2, 3-1 over two sets, tampering
./build/test_pqspark big                     # also 8 inputs, 16 outputs
./build/bench_pqspark 10 1 "0-1 1-2 2-2 4-2 8-2" 0   # runs, fold threads, shapes, one set per input (0/1)
```

Implemented from the spec: coin map and coin matrices, H_c, nullifier with its 11 remainder bits, set padding and
digest, statement encoding, SHAKE256 Fiat-Shamir with one oracle per round and exact sampling (the challenge c
uses the exact integer norm test; its first test vector matches the project's pqspark_ref.py), the sign in the
Ajtai part with its own response z_b, signed range checks, one joint bimodal rejection step over (z1, z_b, z_e),
the restart on a large range-proof shift, A2 = [A2' | I], c* in the first message, and one challenge per recursion
level for all inputs.

Where it departs from the spec, or fills something the spec leaves open:

- **Recursion mod p at every level.** As in the ring signature above, w_j is committed as values mod p and every
  membership check is multiplied by q2. The spec words the deeper levels as plain Z_q equations. Level challenges
  and the membership batching weights are drawn uniform mod q, as specified, and reduced mod p.
- **z2 has its own rejection step.** The spec's joint step (soundness document, Lemma Z) covers z1, z_b and z_e
  and does not say how z2 = y2 + c s2 is rejected. Here s2 is fresh and ternary each attempt and z2 gets a
  bimodal step of its own, as in the ring signature. Expected attempts are then 4.67, not 3.3 (measured 4.89 over
  300 mint proofs).
- **No commitment compression** (LNP22 App. A). Sizes are the uncompressed ones and match the project's size
  model to within 1 KB at the small shapes (mint 18.7 KB, 1-2 34.5 KB, 2-2 44.8 KB, 8-2 111.0 KB, 8-16 147.2 KB).
- **Proof bytes** follow this file's own layout (fixed-width coefficients, Golomb-Rice responses, canonical
  padding); the spec leaves the layout open. Matrix labels ("A_s", ..., "A1", "A2", "B") are this file's choice.
- **Four garbage polynomials** through the trace trick (LNP22 Sec. 4.4) for the 8 batching rows, so the proof has
  11 n + 9 BDLOP rows; n_cm and m2 per shape come from the size model's table (`src/pqspark_shapes.inc`).
- **Inputs on the same anonymity set share one fold**, which the shared level challenges allow. A transaction
  whose inputs all spend from one set pays for one pass over that set.
- **Not implemented:** the KEM, addresses, the payload and tx_digest, consensus rules. The prover checks its
  witness against the statement and refuses otherwise; there is no test that drives the verifier with a
  malicious prover beyond tampering with honest proofs and statements.

Timings (cloud Xeon 2.3 GHz, one thread, -O3 without -march; `results/pqspark_*`), one set of 2^15 coins for all
inputs / one set per input:

| Shape (in, out) | Verify (ms) | Prover, one attempt (ms) | Proof (KB) |
| --- | --- | --- | --- |
| 0, 1 | 4.1 | 5.9 | 18.7 |
| 1, 2 | 38 | 43 | 34.5 |
| 2, 2 | 46 / 66 | 54 / 76 | 44.8 |
| 4, 2 | 63 / 120 | 78 / 136 | 67.3 |
| 8, 2 | 103 / 242 | 133 / 273 | 111.0 |
| 8, 16 | 145 | 197 | 147.2 |

The prover needs 4.67 attempts on average, and every attempt repeats the fold. Not counted: building a set
(H_c and digest for 2^15 coins, 0.4 s once, incremental on a node) and expanding a shape's commitment keys
(4 to 74 ms once per shape).

## Known shortcuts (benchmark-grade, not production)

- Gaussian sampling rounds a Box-Muller sample; not constant time and only statistically close to D_s.
- The challenge-norm test uses doubles (`-ffp-contract=off` keeps it identical across CPUs).
- Rejection sampling and all arithmetic branch on secrets.
- The same holds for the PQ Spark prover; its verifier's norm checks use doubles.
