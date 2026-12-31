# Wallet and node walkthrough

These two programs are separate CMake projects. Both use the installed
[`<bloom/application.h>`](../include/bloom/application.h) API and link `bloom::lrs`.
The library owns the ring, computes its digest, encodes complete signatures and
checks them before returning a tag.

**Use throwaway data only.** The key backups are unencrypted and unauthenticated.
This demo inherits the research signer's timing and sampling limitations.
There is no wallet encryption, network protocol or persistent spent database.

## Run it

For an automated check, run `sh tests/installed.sh` from the repository root.
It builds and relocates an installation in a temporary directory, runs both
programs with both profiles, checks linkability and failure paths, and
removes the test data.

For an interactive run, start at the repository root on macOS or Linux with a
single-configuration CMake generator, CMake 3.22+, a C++20 compiler supporting
`unsigned __int128`, system threads and `getentropy()`.

```sh
cmake -S . -B build/lib -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBLOOM_LRS_BUILD_APP=ON
cmake --build build/lib --parallel
cmake --install build/lib --prefix "$PWD/build/prefix"
for app in wallet node; do
    cmake -S "examples/$app" -B "build/$app" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
    cmake --build "build/$app" --parallel
done
```

Initialize a new test directory. The wallet generates 512 keys, retains backups
for Alice at position 0 and Bob at position 1, and saves the ordered public ring.
The other 510 signing keys are discarded. Each subsequent wallet invocation
restores its signing key from disk. It refuses to overwrite an existing output.

```sh
wallet=build/wallet/bloom-wallet
node=build/node/bloom-node
data=$(mktemp -d)/demo
"$wallet" init "$data"
printf 'first payment' > "$data/first"
printf 'second payment' > "$data/second"
"$wallet" sign "$data/alice.key" "$data/ring.bin" 0 "$data/first" "$data/a.sig"
"$wallet" sign "$data/alice.key" "$data/ring.bin" 0 "$data/second" "$data/b.sig"
"$wallet" sign "$data/bob.key" "$data/ring.bin" 1 "$data/first" "$data/c.sig"
```

The node needs only the public ring, the message and the signature. In a real
integration the node selects the correct ring and message from its own state.
The input message is the exact contents of a file, up to 1 MiB in the demos.

```sh
"$node" "$data/ring.bin" "$data/first"  "$data/a.sig" > "$data/a.tag"
"$node" "$data/ring.bin" "$data/second" "$data/b.sig" > "$data/b.tag"
"$node" "$data/ring.bin" "$data/first"  "$data/c.sig" > "$data/c.tag"
cmp -s "$data/a.tag" "$data/b.tag" && echo "Alice's two signatures link"
if ! cmp -s "$data/a.tag" "$data/c.tag"; then echo "Bob has a different tag"; fi
```

To check several inputs together, pass 1 to 512 message/signature pairs
for the default profile or up to 4,096 for the larger profile.
The node prepares the ring once and verifies each pair separately.

```sh
"$node" "$data/ring.bin" "$data/first" "$data/a.sig" "$data/first" "$data/c.sig"
```

Alice and Bob produce two lines in input order, each with 512 lowercase hex
characters. Using Alice's two signatures together would repeat a verified tag,
even though the messages differ. The node rejects the whole group in that case.

An invalid signature or duplicate tag gives exit 1. A local error such as a
missing file or incomplete pair gives exit 2. The node waits until every check
passes before writing any tags. Use the output only on exit 0. Diagnostics go
to stderr. Remove the throwaway directory after testing.

### Using 4,096 keys

Both programs default to `--profile 512`. For a larger ring, pass
`--profile 4096` first on every invocation. Each program checks the ring
against your selection. A ring profile mismatch gives exit 2.

```sh
large=$(mktemp -d)/demo
"$wallet" --profile 4096 init "$large"
printf 'first payment' > "$large/first"
"$wallet" --profile 4096 sign "$large/alice.key" "$large/ring.bin" 0 "$large/first" "$large/a.sig"
"$node" --profile 4096 "$large/ring.bin" "$large/first" "$large/a.sig"
```

## Using the library

```cmake
find_package(bloom_lrs CONFIG REQUIRED COMPONENTS application)
target_link_libraries(my_app PRIVATE bloom::lrs)
```

Both demos use `PreparedRing::read(input, profile)` on a binary stream with
exactly one ring. It reads one key at a time without seeking and requires EOF after
the last key. Use `PreparedRing::decode(bytes)` for a ring already in memory.
The snapshot retains the ordered coefficients and digest after the input closes.

For the wallet, restore a `SigningKey` and call `ring.sign(index, key, message)`. Signing checks
that the key matches the requested position. Both generation and signing
obtain fresh randomness from the OS and propagate errors. The backup contains
the original key-generation seed. Restoring it uses the same keygen algorithm.
`SigningKey` clears its seed and expanded key on destruction or replacement.
The caller owns the bytes returned by `backup()` or supplied to `restore()`.
Use `clear_secret(bytes)` before resizing or releasing them. The wallet's
[`Backup` guard](wallet/main.cpp) does this even when file I/O or restore fails.
This clears the in-memory buffer only. The files remain plaintext.

On the node, decode the local ring once and reuse that immutable object.
`ring.verify(message, signature)` returns an optional `VerifiedTag`. Its
`bytes()` view borrows the tag's storage. Tags compare across messages, ring
snapshots and both profiles. Signatures themselves bind to
the exact ring order. Use `std::set<VerifiedTag>` to detect repeated tags
without parsing signatures. The demo starts with an empty set each run.
The caller selects acceptable snapshots and handles spent history and rollback.
Treat local exceptions separately from a verification result of `std::nullopt`.

### Message slices

Use `sign_view` and `verify_view` for a contiguous message already in a packet.
Validate the offset and length against the packet size before taking the slice.

```cpp
auto message = std::span(packet).subspan(offset, length);
auto signature = ring.sign_view(index, key, message);
auto tag = ring.verify_view(message, signature);
```

Keep the input bytes alive and unchanged until each call returns. Both these
methods and the original `sign` and `verify` hash the same bytes without a
message-sized copy. For a fixed profile, extra memory is independent of message
length. Hashing time still grows with length, so set an input limit locally.

### Limiting wallet work

Use `try_sign` to cap the number of attempts for one call. A wallet can
also pass a cancellation flag shared with its worker.

```cpp
std::atomic_bool cancel{false};
auto signature = ring.try_sign(index, key, message, 8, &cancel);
```

The limit includes the first attempt. Pass `std::nullopt` for cancellation
without a cap, or omit the flag for a cap alone. Keep the flag alive until
the call returns. To cancel, set it to true from another thread and leave it
set. After key and index validation, a zero limit or an already requested
stop skips the OS randomness request.
The signer checks for a stop before each attempt. An attempt in progress can
still succeed, so the limit gives no wall-clock deadline.

Exhaustion and cancellation return an empty optional. Input and system errors
still throw. A new call uses fresh randomness. Existing `sign` and `sign_view`
calls retain their unlimited retry behavior.

## Application contract v1

The stable C++ surface is [`bloom::app`](../include/bloom/application.h).
Within v1, existing calls and valid encodings keep their meaning. Incompatible
encodings require a new version. Profile IDs are permanent. Rebuild consumers
when updating the library. The pre-v1 one-argument calls still work. Code that
stores a pointer to a ring factory must include the new `Profile` argument.

| Local profile | Wire ID | Set I depth `k` | Keys | Ring bytes |
| --- | --- | --- | --- | --- |
| `Profile::ring_512` (default) | 1 | 1 | 512 | 131,080 |
| `Profile::ring_4096` | 2 | 2 | 4,096 | 1,048,584 |

Pass the expected profile as the last argument of `PreparedRing::from_keys`,
`decode` or `read`. The caller selects it from local policy before reading input.
`ring.profile()` reports that choice. Use `key_count(profile)` and
`encoded_ring_size(profile)` for limits. The original constants `ring_size`
and `ring_bytes` always describe profile 1.

Both profiles use Set I, `sec128 = true` and the setup seed `42 4c 52 53 01`
followed by 27 zero bytes. They share keys, backups and the tag namespace.
Changing profiles does not reset spent history. The choice of profile makes
no deployment or security-level recommendation.

Malformed backups, invalid rings, unknown profiles and signing key/index
mismatches throw `std::invalid_argument`. Verification returns `std::nullopt`
for an invalid signature, including a profile mismatch. Entropy failures
throw `std::system_error`. Stream errors reported through `badbit` throw
`std::ios_base::failure` with the default exception mask.

### Serialization

File headers and lengths use unsigned little-endian integers. Every file starts with eight
bytes. Bytes 0–3 are ASCII `BLRS`, byte 4 is version 1, byte 5 is the kind,
byte 6 is the profile ID (always 1 for backups), and byte 7 is zero.
Unknown versions, wrong kinds, unexpected IDs, nonzero reserved bytes and
trailing data are rejected. Messages are the exact bytes supplied by the caller.

| Kind | Contents after the header | Total bytes |
| --- | --- | --- |
| 1 • wallet backup | 32-byte secret key-generation seed | 40 |
| 2 • public ring | Ordered public keys, no duplicates | See profile table |
| 3 • signature | 256-byte tag, 4-byte proof length, then that many proof bytes | 268 + proof length |

A public key or tag contains two consecutive polynomials, each with coefficients
0 through 63 in order. Each coefficient is a little-endian unsigned 16-bit
integer below 65,437. Public keys must be nonzero. The ring digest is the first
32 bytes of SHAKE128 over ASCII `ring` followed by the ordered key bytes
(omit the header). The signature contains no signer position, ring digest or signing key.

### Version 1 proof

The proof starts at byte offset 268. Its length must be 1 to 65,536 bytes
inclusive and match the remaining file size. Read the fields below as one
continuous bitstream, least significant bit first within each byte and each
integer. Only the last byte may have padding, and its unused high bits must
be zero. Each proof polynomial stores 64 unsigned 32-bit coefficients in
index order, each below 4,294,564,873, with the omissions shown for `h`.

| Field in wire order | Encoding |
| --- | --- |
| `tA` | 21 polynomials |
| `tb_ty` | 1 sign commitment followed by 4 mask commitments, one polynomial each |
| `z3` | 256 signed Rice values with K = 9 |
| `tw`, `tg` | `k` polynomials followed by 4 polynomials |
| `h` | 4 polynomials, each omitting indices 0 and 32 (restore both as zero) |
| `tv` | 2 polynomials, `t` then `v` |
| `cseed` | 32 successive 8-bit values |
| `z1` | `64 × (17 + k)` signed Rice values with K = 12 |
| `z2` | `64 × (61 + k)` signed Rice values with K = 13 |

For a signed Rice value with magnitude `a`, write `a >> K` one bits (at most
48), a zero bit, then the low K bits of `a`. Append a sign bit only for a
nonzero magnitude (1 for negative, 0 for positive).

Readers require an exact version and profile match. Signers may produce
different proofs for the same message. Both [fixed signatures](../tests/vectors/README.md)
must still verify under their respective profiles.
