# Set I verification fixture

`test_lrs` replays [set1-k1.sig](set1-k1.sig) for `max_k >= 1`. The verifier must
accept this previously generated signature and reject a truncated message or a
rotated ring. Keep this file fixed when changing the signer. Add a separately
named fixture if the format changes intentionally.

The proof and tag came from [PR #4 at e56932c](https://github.com/reubenyap/bloom-lrs/pull/4)
on macOS arm64 using Apple Clang 21, C++20, `-O3 -ffp-contract=off`. The file
uses [PR #5's experimental profile 1](https://github.com/reubenyap/bloom-lrs/pull/5).
This is a regression check against that implementation. All seeds are public test data.

| Input | Value |
| --- | --- |
| Parameters | Set I, k = 1, sec128 = true |
| Setup seed | Hex `42 4c 52 53 01` padded with zeros to 32 bytes |
| Ordered ring | Generate keys 1 through 512. Each seed is the 16-bit little-endian key number followed by 30 zero bytes. |
| Signer | Key 172, zero-based index 171 |
| Message | Hex `42 4c 00 4f 4d` |
| Signing randomness | Hex `2a` followed by 31 zero bytes |
| Ring digest | `f96916e644d69511e3efc384866963d9b36e5db9410fdd3afde6ae386a135d38` |

The 19,942 bytes are the header `42 4c 52 53 01 03 01 00`, 128 little-endian
16-bit tag coefficients, a little-endian 32-bit proof length and 19,674 raw
proof bytes. The file's SHA-256 is
`6c31791a522eca083d8871795b82f6d5bb712fb434d3179f0cfca2c2ee5f0f27`.
