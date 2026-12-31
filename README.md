# bloom-lrs

A portable C++20 implementation and benchmark suite for the BLOOM-based lattice linkable ring signature
("Linkable Ring Signatures from BLOOM Using the Falafl Model"), built to assess it for Firo.

Status: complete sign / verify / link for parameter sets 0, I and II at both proof-system security levels,
with correctness tests. Research code: not constant time, not audited.

## Application API v1

Use [`<bloom/application.h>`](include/bloom/application.h) for wallet and node
integration. The [v1 contract](examples/README.md#application-contract-v1) covers
the C++ source API and serialized bytes. The low-level research headers and
binary ABI are outside that guarantee. Rebuild consumers with matching headers.

Choose a profile locally when preparing a ring. Existing calls default to 512 keys.

```cpp
using namespace bloom::app;
auto ring = PreparedRing::decode(ring_bytes_from_local_state, Profile::ring_4096);
auto tag = ring.verify(message, signature);  // std::nullopt for an invalid signature
```

Signing and verification read the message directly from the caller's buffer.
For a message inside a larger packet, use [`sign_view` and `verify_view`](examples/README.md#message-slices).

## Wallet and node demo

Run `sh tests/installed.sh` from the repository root for an end-to-end check. It installs
the library, moves the installation, and builds two independent C++ projects. The wallet
restores test keys and signs binary messages. The node verifies the signatures without
the keys and returns a linkability tag only on success.

The [demos](examples/README.md) default to 512 keys and also support
[`--profile 4096`](examples/README.md#using-4096-keys). They use unencrypted
test backups. Never use them for real funds.

## Build, test, benchmark

```sh
cmake -S . -B build -DBLOOM_LRS_BUILD_BENCHMARKS=ON
cmake --build build -j
ctest --test-dir build                 # or ./build/test_lrs 3 for rings up to 32,768 keys
./build/bench_lrs 5 1 0 20 1           # max k, set, sec128, runs, threads (sign and verify)
./build/bench_kernels 21               # fold kernel alone, single- and multi-threaded
```

The CMake build requires CMake 3.22+, system threads, and GCC or Clang with C++20 and
`unsigned __int128` support. Benchmarks are opt-in. The application API defaults to on
when `getentropy()` is available. The demos target macOS and Linux.
The Spark baseline (Grootle and Chaum proofs from a pinned Firo commit) is under `baseline/firo/`.

### Install and link

Install each build variant into a fresh prefix with `cmake --install build --prefix "$PWD/prefix"`.
Configure the consuming project with `-DCMAKE_PREFIX_PATH="$PWD/prefix"` from the same directory.

```cmake
find_package(bloom_lrs 0.1.0 EXACT CONFIG REQUIRED COMPONENTS application)
target_link_libraries(my_app PRIVATE bloom::lrs)
```

The package version is independent of the v1 wire format. Use `core` for the
low-level API available in every build. The `application` component requires
`BLOOM_LRS_BUILD_APP=ON`. Unversioned lookups still work. Versioned lookups
require the matching three-part version. Shared library names include the
full version. Rebuild consumers when upgrading.

### Sanitizer tests

[CI](.github/workflows/tests.yml) runs Clang CTest builds with ASan and UBSan
on the static library, TSan on the shared library, and UBSan on the core alone.
Use a fresh build directory for each configuration. For example, run

```sh
CXX=clang++ CXXFLAGS="-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer" \
  cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=RelWithDebInfo -DBLOOM_LRS_BUILD_APP=ON
cmake --build build-asan --parallel 2
ctest --test-dir build-asan --output-on-failure --no-tests=error
```

On Linux, static application builds also run an isolated CTest executable
that simulates entropy and allocation failures. Only that executable replaces
the allocation functions and wraps `getentropy`.

## Low-level research API

Rebuild low-level consumers when upgrading from the benchmark version. Storing
the squared Gaussian widths changes the layout of `Params` and `PublicParams`.
Use `make_params` and keep headers and binaries from the same build.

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
3. z3 = y3 + R (b s1, b) (its rejection test comes at the end, jointly with z1) -> recursion challenges phi_1
4. for each level j: t_j (commits b w_j) -> phi_{j+1}  (BLOOM Figs. 8-9)
5. t_g (4 garbage polys) -> Type-2 batching challenges (8 rows)
6. h_1..h_4 (trace trick, LNP22 Sec. 4.4) -> mu (Type-1 batching)
7. w, t, v (LNP22 Fig. 6 quadratic proof) -> challenge c
8. z1 = y1 + c b s1, z2 = y2 + c s2, with bimodal rejection (BLOOM Fig. 3): one joint test on (z1, z3), which share
   the sign b, then one on z2

On any rejection the prover restarts with a fresh sign b, as the bimodal analysis requires. The prover's randomness
is hedged: it is derived from the caller's rnd, the secret key, the index and the whole statement, so reusing rnd
across two messages does not reveal the key.

## Where this differs from the papers

- **Recursion mod p.** The ring relation T v = A s holds mod p, so every recursion challenge and folded matrix
  is mod p (stored as uint16) and each membership check is multiplied by q2 to become a relation mod q.
  BLOOM writes these over Z_q; since q1 = p, the knowledge error per level is the same 1/p.
- **Rejection order.** z3 comes before the recursion challenges (R is still drawn after the commitment to s1, and
  z3's well-formedness is proven in the later Type-2 batch), but its rejection test runs after c, jointly with z1's:
  z1 and z3 share the sign b, and two separate cosh tests would leave the accepted pair correlated through b, so
  it would not be the pair of independent Gaussians the simulator of BLOOM.pdf Thm. 2.6 outputs. Every attempt
  therefore runs the fold: about 3.3 folds per signature instead of 2.0.
- **Tag as a Type-1 relation.** q2 (B s' - u b) = 0 is proven over R_q directly (batched with mu) rather than
  coefficient by coefficient in the Type-2 batch. Equivalent, fewer ring products.
- **Sign in the range proof.** The binary proof covers (b + 1)/2, so the projection R also covers b's constant
  coefficient; s3 uses ||e|| = sqrt(md + k + 2) instead of sqrt(md + k + 1).
- **l = 8,** per the LRS draft's footnote (BLOOM's l = 16 conflicts with l d~ <= d).
- **No commitment compression** (BLOOM's 13.1 KB applies LNP22 App. A; deferred). Sizes match the
  uncompressed formula of BLOOM.pdf Sec. 6 minus about 1 bit per Gaussian coefficient, because z1, z2, z3 are
  Golomb-Rice coded instead of the "2.57 + ceil(log s)" bound.
- **Ring digest.** The ring is bound into the transcript through a digest the caller computes once per ring
  (hashing 512 MB per signature at N = 2^21 would dominate everything else). `ring_digest` also refuses rings
  holding a key with a coefficient >= p or the zero key; `verify` trusts the digest it is given, so a verifier must
  compute it itself from the ring it holds.

## Parallel signing

Signing uses one thread by default. Call `bloom::set_signing_threads(4)` on the
signing thread to use up to four threads including the caller. Each sign call
has its own budget, capped at the reported hardware concurrency. Ring folding
and Gaussian sampling use it in turn. The small range mask stays serial.

The setting persists on the calling thread. Pass `1` to force serial signing or
`0` to restore serial sampling and the existing `set_fold_threads` setting.
Verification still follows `set_fold_threads`. The benchmark sets both limits.

The caller draws the same SHAKE bytes in the same order at every setting.
Workers process disjoint blocks. Their input buffer is wiped after they finish.

## Signer hardening

The low-level `sign` call requires a nonzero binary key of the expected length.
It writes each selector slot and reads each folded column in order, using masks
to select the signer's position. This adds one sequential pass per fold.
`PreparedRing::sign` also scans the entire ring to check the key at that position.

Each low-level `SecretKey` clears its live bytes on destruction or assignment.
It remains copyable. If you need to resize or replace the public `.s` vector
directly, call `key.wipe()` first. Callers own their seeds and any copies they make.

Scope guards clear the signer's masks, responses and polynomial work buffers
on return, retry or exception. SHAKE clears its state and permutation scratch.
The mask and wipe helpers use GCC/Clang compiler barriers. Cleanup cannot
guarantee erasure of every temporary, register, stack copy or OS-managed copy.

### Gaussian masks and bimodal rejection

The [sampler](src/gaussian.h) uses the integer squared widths and 192 fractional
bits. Each block of 64 coefficients consumes 128 proposals of 52 bytes each.
Every proposal scans the full cumulative table and all 64 output slots. The
first 64 accepted values are kept. Too few values invalidate the entire attempt.
Regenerate the tables with `python3 tools/gen_gaussian.py`.

The signer evaluates the joint test for z1 and z3 and the separate test for z2
before a single retry decision. Their log M values are 61/72 and 25/72.
The private signing stream uses a new label, so the same test seeds produce
different proofs. Key generation, tags, the transcript and verification are unchanged.

These routines use fixed work for a given vector length. Whole signing attempts
can still repeat. Arithmetic, other random draws and proof encoding remain
variable-time. The sampler and generated machine code need independent review.
