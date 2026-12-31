#!/bin/sh
# From the repository root, run sh tests/installed.sh with a single-config generator.
# EXPORT_CASE saves public wallet output. Each argument is a case to replay on this node.
set -eu

work=$(mktemp -d "${TMPDIR:-/tmp}/bloom-lrs.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM
work=$(cd "$work" && pwd)

cmake -S . -B "$work/lib" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    -DBLOOM_LRS_BUILD_APP=ON -DBUILD_SHARED_LIBS="${BUILD_SHARED_LIBS:-OFF}"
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
    "$wallet" --profile 512 sign bob.key ring.bin 1 first bob.sig

    dd if=alice.key of=short.key bs=1 count=39 2>/dev/null
    cp alice.key long.key
    printf x >> long.key
    for key in short.key long.key .; do
        status=0
        "$wallet" sign "$key" ring.bin 0 first bad.sig 2>error || status=$?
        [ "$status" -eq 2 ] && [ ! -e bad.sig ] || fail "Invalid backup accepted"
    done
    rm short.key long.key

    # Both ends of the allowed message size range are valid.
    : > empty
    "$wallet" sign alice.key ring.bin 0 empty empty.sig
    dd if=/dev/zero of=limit bs=1024 count=1024 2>/dev/null
    "$wallet" sign alice.key ring.bin 0 limit limit.sig
    cp limit oversized
    printf x >> oversized
    status=0
    "$wallet" sign alice.key ring.bin 0 oversized oversized.sig 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -e oversized.sig ] || fail "Wallet accepted an oversized message"
    status=0
    "$wallet" sign alice.key ring.bin 0 . dir.sig 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -e dir.sig ] || fail "Wallet accepted a directory"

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
    verify empty empty
    verify limit limit
    cmp -s alice.tag again.tag || fail "Same key did not link"
    if cmp -s alice.tag bob.tag; then fail "Different keys linked"; fi

    # Check both orders so sorted output cannot pass by chance.
    "$node" ring.bin first bob.sig second again.sig > group.tags
    cat bob.tag again.tag | cmp -s - group.tags || fail "Wrong group output"
    "$node" ring.bin second again.sig first bob.sig > group.tags
    cat again.tag bob.tag | cmp -s - group.tags || fail "Wrong reversed group output"

    expect_no_tags() {
        expected=$1
        shift
        status=0
        "$node" ring.bin "$@" > invalid.tag 2>error || status=$?
        [ "$status" -eq "$expected" ] && [ ! -s invalid.tag ] || fail "Expected exit $expected and no tags for $*"
    }
    expect_no_tags 2
    expect_no_tags 1 second alice.sig
    expect_no_tags 2 first missing.sig
    expect_no_tags 2 . empty.sig
    expect_no_tags 2 first .
    expect_no_tags 2 oversized limit.sig  # oversized message is a local error
    expect_no_tags 1 first oversized      # oversized signature is invalid
    expect_no_tags 1 first alice.sig first bob.sig second again.sig
    expect_no_tags 1 first alice.sig second bob.sig
    expect_no_tags 2 first alice.sig first missing.sig
    expect_no_tags 2 first alice.sig second

    status=0
    "$wallet" --profile 1024 init unknown 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -e unknown ] || fail "Wallet accepted an unknown profile"
    "$wallet" --profile 4096 init large
    [ "$(wc -c < large/ring.bin)" -eq 1048584 ] || fail "Wrong ring size for 4096 keys"
    "$wallet" --profile 4096 sign large/alice.key large/ring.bin 0 first large/alice.sig
    "$node" --profile 4096 large/ring.bin first large/alice.sig > large/alice.tag
    [ "$(wc -c < large/alice.tag)" -eq 513 ] || fail "Wrong tag length for 4096 keys"
    expect_no_tags 1 first large/alice.sig

    # A valid ring must still match the locally selected profile.
    status=0
    "$wallet" --profile 512 sign large/alice.key large/ring.bin 0 first wrong.sig 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -e wrong.sig ] || fail "Wallet accepted a 4096-key ring as 512"
    status=0
    "$node" --profile 4096 ring.bin first alice.sig > invalid.tag 2>error || status=$?
    [ "$status" -eq 2 ] && [ ! -s invalid.tag ] || fail "Node accepted a 512-key ring as 4096"
)

# Only exchange public data. Always run the locally built node.
if [ -n "${EXPORT_CASE:-}" ]; then
    mkdir "$EXPORT_CASE"
    data="$work/data"
    cp "$data/ring.bin" "$data/first" "$data/alice.sig" "$data/alice.tag" "$EXPORT_CASE/"
    mkdir "$EXPORT_CASE/large"
    cp "$data/large/ring.bin" "$data/large/alice.sig" "$data/large/alice.tag" "$EXPORT_CASE/large/"
fi
for dir do
    echo "Verifying wallet output from $dir"
    "$node" "$dir/ring.bin" "$dir/first" "$dir/alice.sig" > "$work/received.tag"
    cmp "$dir/alice.tag" "$work/received.tag"
    echo "Verifying 4096-key wallet output from $dir"
    "$node" --profile 4096 "$dir/large/ring.bin" "$dir/first" "$dir/large/alice.sig" > "$work/received.tag"
    cmp "$dir/large/alice.tag" "$work/received.tag"
done
echo "Installed wallet and node tests passed"
