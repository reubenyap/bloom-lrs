// Isolated Linux static-link test. No failure switches in the library.
#include <bloom/application.h>
#include <bloom/lrs.h>

#include <cerrno>
#include <cstdlib>
#include <new>
#include <stdexcept>
#include <system_error>
#include <utility>

using namespace bloom::app;

extern "C" int __wrap_getentropy(void*, std::size_t) {
    errno = EIO;
    return -1;
}

static thread_local bool fail_next_allocation = false;
static thread_local std::span<const unsigned char> watched;

void* operator new(std::size_t size) {
    if (std::exchange(fail_next_allocation, false)) throw std::bad_alloc();
    if (auto* p = std::malloc(size ? size : 1)) return p;
    throw std::bad_alloc();
}

void operator delete(void* p) noexcept {
    // Inspect only the synthetic key's allocation, immediately before free.
    if (p && p == watched.data()) {
        for (auto byte : watched) if (byte != 0) std::abort();
        watched = {};
    }
    std::free(p);
}
void operator delete(void* p, std::size_t) noexcept { ::operator delete(p); }

static void check_key_cleanup() {
    {
        bloom::SecretKey key{Bytes(32, 0xaa)};
        watched = key.s;
        key = bloom::SecretKey{Bytes(32, 0xbb)};
        if (!watched.empty()) throw std::runtime_error("Old key was not released");
        watched = key.s;
    }
    if (!watched.empty()) throw std::runtime_error("Key was not released");
}

static void expect_entropy_error(auto operation) {
    try { operation(); }
    catch (const std::system_error& e) {
        if (e.code() == std::errc::io_error) return;
        throw;
    }
    throw std::runtime_error("Expected an entropy failure");
}

int main() {
    check_key_cleanup();
    expect_entropy_error([] { SigningKey::generate(); });

    Bytes backup{'B', 'L', 'R', 'S', 1, 1, 1, 0};
    backup.resize(wallet_size);
    std::vector<PublicKey> keys;
    for (std::size_t i = 1; i <= ring_size; ++i) {
        backup[header_size] = std::uint8_t(i);
        backup[header_size + 1] = std::uint8_t(i >> 8);
        keys.push_back(SigningKey::restore(backup).public_key());
    }
    const auto signer = SigningKey::restore(backup);
    const auto ring = PreparedRing::from_keys(keys);
    expect_entropy_error([&] { (void)ring.sign(keys.size() - 1, signer, {}); });

    // A failed export must leave the original key usable.
    fail_next_allocation = true;
    try { (void)signer.backup(); }
    catch (const std::bad_alloc&) {
        if (signer.backup() != backup) throw std::runtime_error("Key changed after failed backup");
        return 0;
    }
    throw std::runtime_error("Expected a backup allocation failure");
}
