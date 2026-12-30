#include "bloom/shake.h"
#include "wipe.h"

#include <bit>

namespace bloom {
namespace {

constexpr uint64_t RC[24] = {
    0x0000000000000001, 0x0000000000008082, 0x800000000000808a, 0x8000000080008000,
    0x000000000000808b, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
    0x000000000000008a, 0x0000000000000088, 0x0000000080008009, 0x000000008000000a,
    0x000000008000808b, 0x800000000000008b, 0x8000000000008089, 0x8000000000008003,
    0x8000000000008002, 0x8000000000000080, 0x000000000000800a, 0x800000008000000a,
    0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008};
constexpr int ROT[25] = {0, 1, 62, 28, 27, 36, 44, 6, 55, 20, 3, 10, 43, 25, 39, 41, 45, 15, 21, 8, 18, 2, 61, 56, 14};

void keccak_f(std::array<uint64_t, 25>& a) {
    uint64_t c[5], b[25];
    detail::WipeOnExit clear_c(c);
    detail::WipeOnExit clear_b(b);
    for (uint64_t rc : RC) {
        for (int x = 0; x < 5; x++) c[x] = a[x] ^ a[x + 5] ^ a[x + 10] ^ a[x + 15] ^ a[x + 20];
        for (int x = 0; x < 5; x++) {
            uint64_t d = c[(x + 4) % 5] ^ std::rotl(c[(x + 1) % 5], 1);
            for (int y = 0; y < 25; y += 5) a[y + x] ^= d;
        }
        for (int x = 0; x < 5; x++)
            for (int y = 0; y < 5; y++) b[y + 5 * ((2 * x + 3 * y) % 5)] = std::rotl(a[x + 5 * y], ROT[x + 5 * y]);
        for (int y = 0; y < 25; y += 5)
            for (int x = 0; x < 5; x++) a[y + x] = b[y + x] ^ (~b[y + (x + 1) % 5] & b[y + (x + 2) % 5]);
        a[0] ^= rc;
    }
}

// Little-endian lane access, independent of host byte order.
void xor_byte(std::array<uint64_t, 25>& s, std::size_t i, uint8_t v) { s[i / 8] ^= uint64_t(v) << (8 * (i % 8)); }
uint8_t get_byte(const std::array<uint64_t, 25>& s, std::size_t i) { return uint8_t(s[i / 8] >> (8 * (i % 8))); }

} // namespace

Shake128::Shake128(std::span<const uint8_t> in) : Shake128(in, {}) {}

Shake128::Shake128(std::span<const uint8_t> prefix, std::span<const uint16_t> words,
                   std::span<const uint8_t> suffix) {
    std::size_t i = 0;
    auto absorb = [&](uint8_t v) {
        xor_byte(s, i++, v);
        if (i == RATE) { keccak_f(s); i = 0; }
    };
    for (auto v : prefix) absorb(v);
    for (auto w : words) {
        absorb(uint8_t(w));
        absorb(uint8_t(w >> 8));
    }
    for (auto v : suffix) absorb(v);
    xor_byte(s, i, 0x1f);
    xor_byte(s, RATE - 1, 0x80);
}

Shake128::~Shake128() { detail::wipe(s); }

uint8_t Shake128::next_byte() {
    if (pos == RATE) { keccak_f(s); pos = 0; }
    return get_byte(s, pos++);
}

void Shake128::squeeze(std::span<uint8_t> out) {
    for (uint8_t& o : out) o = next_byte();
}

uint32_t Shake128::uniform_mod(uint32_t m) {
    const int bytes = m <= 0x10000 ? 2 : 4;
    const uint64_t range = uint64_t(1) << (8 * bytes);
    const uint64_t limit = range - range % m; // accept below a multiple of m: unbiased
    for (;;) {
        uint64_t v = 0;
        for (int i = 0; i < bytes; i++) v |= uint64_t(next_byte()) << (8 * i);
        if (v < limit) return uint32_t(v % m);
    }
}

} // namespace bloom
