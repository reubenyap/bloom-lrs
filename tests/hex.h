// Compact known answers for public test vectors.
#pragma once
#include "bloom/shake.h"

#include <cstdio>
#include <string>
#include <vector>

inline std::string hex(std::span<const uint8_t> b) {
    std::string s;
    char t[3];
    for (uint8_t v : b) { std::snprintf(t, sizeof t, "%02x", v); s += t; }
    return s;
}

inline std::string shake_hex(std::span<const uint8_t> in, std::size_t n = 32) {
    std::vector<uint8_t> out(n);
    bloom::Shake128(in).squeeze(out);
    return hex(out);
}
