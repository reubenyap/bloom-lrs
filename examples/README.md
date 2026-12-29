# Wallet and node walkthrough

These two programs are separate CMake projects. Both use the installed
[`<bloom/application.h>`](../include/bloom/application.h) API and link `bloom::lrs`.
The library owns the ring, computes its digest, encodes complete signatures and
checks them before returning a tag.

**Use throwaway data only.** The key backups are unencrypted and unauthenticated.
This demo inherits the research signer's timing and sampling limitations. The
profile and encodings are experimental and have no compatibility guarantee.
There is no wallet encryption, network protocol or persistent spent database.

## Run it

For an automated check, run `sh tests/installed.sh` from the repository root.
It builds and relocates an installation in a temporary directory, runs both
programs, checks linkability and failure paths, and removes the test data.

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

To check several inputs together, pass 1 to 512 message/signature pairs.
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

## Using the library

```cmake
find_package(bloom_lrs CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE bloom::lrs)
```

Both demos use `PreparedRing::read(input)` on a binary stream containing exactly
one ring. It reads one key at a time without seeking, and requires EOF after
the last key. Use `PreparedRing::decode(bytes)` for a ring already in memory.
The snapshot retains the ordered coefficients and digest after the input closes.

For the wallet, restore a `SigningKey` and call `ring.sign(index, key, message)`. Signing checks
that the key matches the requested position. Both generation and signing
obtain fresh randomness from the OS and propagate errors. The backup contains
the original key-generation seed. Restoring it uses the same keygen algorithm.

On the node, decode the local ring once and reuse that immutable object.
`ring.verify(message, signature)` returns an optional `VerifiedTag`. Its
`bytes()` view borrows the tag's storage. For this one profile, tags compare
across messages and different ring snapshots. Signatures themselves bind to
the exact ring order. Use `std::set<VerifiedTag>` to detect repeated tags
without parsing signatures. The demo starts with an empty set each run.
The caller selects acceptable snapshots and handles spent history and rollback.
Treat local exceptions separately from a verification result of `std::nullopt`.

## Experimental file format

All integers are unsigned little-endian. Every file below starts with eight
bytes. Bytes 0–3 are ASCII `BLRS`, byte 4 is version 1, byte 5 is the kind,
byte 6 is profile 1, and byte 7 is zero. Unknown headers and trailing bytes
are rejected. No signature can select a different parameter set.

| Kind | Contents after the header | Total bytes |
| --- | --- | --- |
| 1 • wallet backup | 32-byte secret key-generation seed | 40 |
| 2 • public ring | Exactly 512 ordered public keys, no duplicates | 131,080 |
| 3 • signature | 256-byte tag, 4-byte proof length, then that many bytes from the existing proof codec | 268 + proof length |

A public key or tag contains 128 16-bit coefficients in the core's order,
each below 65,437. Public keys must be nonzero. The proof length is between
1 and 65,536 bytes inclusive, with proof validity checked by the core.
The signature contains no signer position, ring digest or signing key.

Profile 1 fixes Set I, `k = 1`, `sec128 = true` and a public setup seed starting
with hex `42 4c 52 53 01` followed by 27 zero bytes. This exercises a recursive
configuration. It makes no deployment or security-level recommendation.
