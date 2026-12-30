// SHAKE128 (FIPS 202) for matrix expansion, sampling and Fiat-Shamir.
#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace bloom {

class Shake128 {
public:
    explicit Shake128(std::span<const uint8_t> input); // absorbs all input, then pads
    // Absorb prefix, little-endian words and suffix in order, padding only once.
    Shake128(std::span<const uint8_t> prefix, std::span<const uint16_t> words,
             std::span<const uint8_t> suffix = {});
    void squeeze(std::span<uint8_t> out);
    uint32_t uniform_mod(uint32_t m); // rejection sampling, m <= 2^32 - 1
    ~Shake128();

private:
    uint8_t next_byte();
    static constexpr std::size_t RATE = 168;
    std::array<uint64_t, 25> s{};
    std::size_t pos = RATE; // bytes of the current block already squeezed
};

} // namespace bloom
