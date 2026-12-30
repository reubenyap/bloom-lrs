// Isolated Linux static-link test. No failure switches in the library.
#include <bloom/application.h>

#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <stdexcept>
#include <system_error>

using namespace bloom::app;

static bool fail_entropy = true;
extern "C" int __real_getentropy(void*, std::size_t);
extern "C" int __wrap_getentropy(void* buffer, std::size_t size) {
    if (!fail_entropy) return __real_getentropy(buffer, size);
    errno = EIO;
    return -1;
}

static thread_local std::size_t max_allocation = SIZE_MAX;

void* operator new(std::size_t size) {
    if (size > max_allocation) throw std::bad_alloc();
    if (auto* p = std::malloc(size ? size : 1)) return p;
    throw std::bad_alloc();
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

static void expect_entropy_error(auto operation) {
    try { operation(); }
    catch (const std::system_error& e) {
        if (e.code() == std::errc::io_error) return;
        throw;
    }
    throw std::runtime_error("Expected an entropy failure");
}

int main() {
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
    expect_entropy_error([&] { (void)ring.try_sign(keys.size() - 1, signer, {}, 1); });
    std::stop_source stopped;
    stopped.request_stop();
    if (ring.try_sign(keys.size() - 1, signer, {}, 0) ||
        ring.try_sign(keys.size() - 1, signer, {}, 1, stopped.get_token()))
        throw std::runtime_error("Expected signing to stop before requesting entropy");

    // Allocate the input first, then disallow a second message-sized allocation.
    fail_entropy = false;
    const Bytes message(4 * 1024 * 1024, 0x5a);
    max_allocation = message.size() - 1;
    const auto signature = ring.sign(keys.size() - 1, signer, message);
    if (!ring.verify(message, signature)) throw std::runtime_error("Large message failed");

    // A failed export must leave the original key usable.
    max_allocation = 0;
    try { (void)signer.backup(); }
    catch (const std::bad_alloc&) {
        max_allocation = SIZE_MAX;
        if (signer.backup() != backup) throw std::runtime_error("Key changed after failed backup");
        return 0;
    }
    throw std::runtime_error("Expected a backup allocation failure");
}
