#!/bin/sh
# From the repository root, run sh tests/installed.sh with a single-config generator.
set -eu

work=$(mktemp -d "${TMPDIR:-/tmp}/bloom-lrs.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
work=$(cd "$work" && pwd)

cmake -S . -B "$work/lib" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DBLOOM_LRS_BUILD_APP=ON
cmake --build "$work/lib" --parallel
cmake --install "$work/lib" --prefix "$work/prefix"
mv "$work/prefix" "$work/relocated"
for app in wallet node; do
    cmake -S "examples/$app" -B "$work/$app" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_PREFIX_PATH="$work/relocated"
    cmake --build "$work/$app" --parallel
done

fail() { echo "$*" >&2; exit 1; }

# Each invocation restores a key. The messages differ only after an embedded NUL.
wallet="$work/wallet/bloom-wallet"
node="$work/node/bloom-node"
"$wallet" init "$work/data"
(
    cd "$work/data"
    printf 'payment\000\001' > first
    printf 'payment\000\002' > second
    "$wallet" sign alice.key ring.bin 0 first alice.sig
    "$wallet" sign alice.key ring.bin 0 second again.sig
    "$wallet" sign bob.key ring.bin 1 first bob.sig

    status=0
    "$wallet" sign alice.key ring.bin 1 first wrong.sig 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -e wrong.sig ] || fail "Signer index mismatch mishandled"
    status=0
    "$wallet" sign bob.key ring.bin 1 first alice.sig 2>error || status=$?
    [ "$status" -eq 2 ] || fail "Wallet overwrote a signature"
    rm alice.key bob.key

    verify() {
        "$node" ring.bin "$1" "$2.sig" > "$2.tag"
        IFS= read -r tag < "$2.tag" || fail "Missing tag or newline"
        [ "${#tag}" -eq 512 ] && [ "$(wc -c < "$2.tag")" -eq 513 ] || fail "Wrong tag length"
        case "$tag" in *[!0123456789abcdef]*) fail "Expected lowercase hex" ;; esac
    }
    verify first alice
    verify second again
    verify first bob
    cmp -s alice.tag again.tag || fail "Same key did not link"
    if cmp -s alice.tag bob.tag; then fail "Different keys linked"; fi

    status=0
    "$node" ring.bin second alice.sig > invalid.tag 2>error || status=$?
    [ "$status" -eq 1 ] && [ ! -s invalid.tag ] || fail "Invalid signature returned success or a tag"
    status=0
    "$node" ring.bin first missing.sig > invalid.tag 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -s invalid.tag ] || fail "Expected a local file error"
)
echo "Installed wallet and node tests passed"
