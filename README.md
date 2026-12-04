# bloom-lrs

A portable C++20 implementation and benchmark suite for the BLOOM-based lattice linkable ring signature
("Linkable Ring Signatures from BLOOM Using the Falafl Model"), built to assess it for Firo.

Status: arithmetic core only (R_q multiplication, SHAKE128, uniform sampling, the linear-in-N fold kernel).
The LNP22 proof system and the full LRS come next.

## Build and test

```sh
cmake -S . -B build
cmake --build build -j
ctest --test-dir build
./build/bench_kernels 21   # CSV; the argument is log2 of the largest ring (21 = 2,097,152 keys)
```

No dependencies beyond a C++20 compiler (GCC or Clang; uses `unsigned __int128`).
