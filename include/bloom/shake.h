// SHAKE128 and SHAKE256 (FIPS 202) for matrix expansion, sampling and Fiat-Shamir.
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace bloom {

class Shake {
public:
    Shake(std::span<const uint8_t> input, std::size_t rate); // absorbs all input, then pads
    void squeeze(std::span<uint8_t> out);
    uint32_t uniform_mod(uint32_t m); // rejection sampling, m <= 2^32 - 1

private:
    std::size_t rate;
    std::array<uint64_t, 25> s{};
    std::size_t pos; // bytes of the current block already squeezed
};

struct Shake128 : Shake { explicit Shake128(std::span<const uint8_t> in) : Shake(in, 168) {} };
struct Shake256 : Shake { explicit Shake256(std::span<const uint8_t> in) : Shake(in, 136) {} };

} // namespace bloom
