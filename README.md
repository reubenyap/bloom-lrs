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
- **Commitment compression** (LNP22 App. A, Fig. 18) with the project's per-shape (n_cm, m2, D, gamma). The prover
  sends the high part of t_A, hashes the high part w1 of w, and replaces the last n_cm polynomials of z2 by a hint.
  The verifier recomputes w1 and the vector u that stands in for the missing response, and bounds ||(z21, u)||
  by B of LNP22 Thm A.2. The hint is 0 for 74% to 94% of coefficients and otherwise almost always 1 or -1.
- **Proof bytes** have one valid encoding and a fixed length per shape. The layout is documented at the top of
  `tools/pqspark_proof_ref.py`, an independent Python decoder that `ctest` runs on the vectors in `tests/vectors`.
  Fields are the Fiat-Shamir messages in order, each byte aligned and hashed exactly as it stands in the proof;
  responses are Golomb-Rice coded with a capped quotient; zero bits pad the proof to the length in the table
  (the mean plus ten standard deviations of the coded part; the prover restarts if a proof does not fit, which
  did not happen in about 600 measured proofs). The spec still leaves the layout open, so this is a proposal for it.
- **One generated table.** `tools/gen_pqspark_shapes.py` writes `src/pqspark_shapes.inc` and
  `tools/pqspark_shapes.json` from the size model's output: dimensions, (D, gamma), code parameters, squared norm
  bounds as integers and proof lengths. The verifier uses no floating point.
- Sizes are in the table above and include 88 to 214 bytes of padding. Before compression the same shapes took
  18,703, 34,520, 44,769, 67,348, 110,980 and 147,196 bytes. Matrix labels ("A_s", ..., "A1", "A2", "B") are this file's choice.
- **Four garbage polynomials** through the trace trick (LNP22 Sec. 4.4) for the 8 batching rows, so the proof has
  11 n + 9 BDLOP rows.
- **Inputs on the same anonymity set share one fold**, which the shared level challenges allow. A transaction
  whose inputs all spend from one set pays for one pass over that set.
- **Not implemented:** the KEM, addresses, the payload and tx_digest, consensus rules. The prover checks its
  witness against the statement and refuses otherwise; there is no test that drives the verifier with a
  malicious prover beyond tampering with honest proofs and statements.

Timings (cloud Xeon 2.3 GHz, one thread, -O3 without -march; `results/pqspark_*`), one set of 2^15 coins for all
inputs / one set per input:

| Shape (in, out) | Verify (ms) | Prover, one attempt (ms) | Proof (bytes) |
| --- | --- | --- | --- |
| 0, 1 | 4.5 | 6.9 | 15,625 |
| 1, 2 | 40 | 46 | 31,265 |
| 2, 2 | 48 / 74 | 58 / 87 | 41,593 |
| 4, 2 | 65 / 139 | 83 / 162 | 63,947 |
| 8, 2 | 104 / 276 | 138 / 318 | 107,178 |
| 8, 16 | 152 | 197 | 143,489 |

The prover needs 4.67 attempts on average, and every attempt repeats the fold. Not counted: building a set
(H_c and digest for 2^15 coins, 0.4 s once, incremental on a node) and expanding a shape's commitment keys
(4 to 74 ms once per shape).

## Known shortcuts (benchmark-grade, not production)

- Gaussian sampling rounds a Box-Muller sample; not constant time and only statistically close to D_s.
- The challenge-norm test uses doubles (`-ffp-contract=off` keeps it identical across CPUs).
- Rejection sampling and all arithmetic branch on secrets.
- The same holds for the PQ Spark prover; its verifier's norm checks use doubles.
