#!/usr/bin/env bash
# Builds the Spark baseline (bench_spark) inside a Firo checkout, compiling only libspark + secp256k1.
# Usage: baseline/firo/build.sh [firo_dir]     Needs: cmake, ninja, Boost headers+libs, OpenSSL, GMP, zlib.
# Then:  <firo_dir>/build/bin/bench_spark 7 > results/spark.csv   (7 = Grootle m, i.e. N = 8^7 = 2,097,152)
#        <firo_dir>/build/bin/bench_spark 5 1 8 32 128           (batch verification of 1, 8, 32 and 128 proofs; "7-7" runs m = 7 only)
set -euo pipefail
FIRO_COMMIT=05f23848a3a40e508186788cd8bb6fe72ccf329c   # firoorg/firo master, 28 Nov 2026
HERE=$(cd "$(dirname "$0")" && pwd)
FIRO=${1:-$HERE/../../build/firo}

if [ ! -d "$FIRO/.git" ]; then
  git init -q "$FIRO"
  git -C "$FIRO" fetch -q --depth 1 https://github.com/firoorg/firo.git "$FIRO_COMMIT"
  git -C "$FIRO" checkout -q FETCH_HEAD
fi

# Local-only build tweaks, never committed to Firo:
# - use the system's shared Boost instead of Firo's depends/ build
sed -i.bak 's/set(Boost_USE_STATIC_RUNTIME ON)/set(Boost_USE_STATIC_RUNTIME OFF)/' "$FIRO/cmake/module/AddBoostIfNeeded.cmake"
# - add the bench_spark target
grep -q bench_spark "$FIRO/src/CMakeLists.txt" || cat "$HERE/bench_spark.cmake" >> "$FIRO/src/CMakeLists.txt"

# bls-dash and tor come only from Firo's depends/; bench_spark never links them, so any existing library satisfies configure.
# (ls fails on the paths that do not exist on this system; only the first hit matters.)
FAKE=$(ls /usr/lib/*/libz.so /usr/lib/libz.dylib /opt/homebrew/lib/libz.dylib 2>/dev/null | head -1 || true)
[ -n "$FAKE" ] || { echo "build.sh: no libz found to stand in for bls-dash and tor" >&2; exit 1; }
cmake -S "$FIRO" -B "$FIRO/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_GUI=OFF -DBUILD_DAEMON=OFF -DBUILD_CLI=OFF -DBUILD_TX=OFF -DENABLE_WALLET=OFF -DWITH_ZMQ=OFF \
  -DBUILD_TESTS=OFF -DBUILD_BENCH=OFF -DENABLE_EXTERNAL_SIGNER=OFF -DENABLE_CRASH_HOOKS=OFF -DWITH_CCACHE=OFF \
  -DBLS_DASH_LIBRARY="$FAKE" -DTOR_LIBRARY="$FAKE" -DBENCH_SPARK_SOURCE="$HERE/bench_spark.cpp"
ninja -C "$FIRO/build" bench_spark
