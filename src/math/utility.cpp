#include "math.hpp"

namespace flux {

#include <stdint.h>
#include <string.h>

u32 ceil(f32 x) {
    u32 bits;
    memcpy(&bits, &x, 4);

    // extract exponent and mantissa
    i32 exp = ((bits >> 23) & 0xFF) - 127;
    u32 frac = (bits & 0x7FFFFF) | 0x800000; // implicit 1

    if (exp < 0) {
        // x < 1 → ceil = 0 if x == 0, else 1
        return x == 0.0f ? 0 : 1;
    }

    if (exp >= 23) {
        // integer already and <= 2^32
        return (u32)x;
    }

    // mask for fractional bits
    u32 mask = (1u << (23 - exp)) - 1;
    u32 fractional = frac & mask;

    u32 integer = frac >> (23 - exp);

    if (fractional == 0)
        return integer; // already an integer
    else
        return integer + 1; // ceil
}

u32 floor(f32 x) {
    u32 bits;
    memcpy(&bits, &x, 4);

    i32 exp = ((bits >> 23) & 0xFF) - 127;
    u32 frac = (bits & 0x7FFFFF) | 0x800000;

    if (exp < 0) {
        // x < 1 → floor = 0
        return 0;
    }

    if (exp >= 23) {
        // already an integer
        return (u32)x;
    }

    u32 integer = frac >> (23 - exp);
    return integer;
}

float fraction_and_exponent(f32 x, i32 &e) {
    u32 bits;
    memcpy(&bits, &x, sizeof(bits));

    u32 sign = bits & 0x80000000u;
    u32 exp = (bits >> 23) & 0xFF;
    u32 frac = bits & 0x7FFFFFu;

    // Handle zero
    if (exp == 0 && frac == 0) {
        e = 0;
        return x;
    }

    // Handle NaN or Inf: return x unchanged and exponent unspecified
    if (exp == 0xFF) {
        e = 0;
        return x;
    }

    // Normalized numbers
    if (exp != 0) {
        // True exponent = exp - 127
        e = (i32)exp - 126; // shift so mantissa ∈ [0.5,1)
        // Set exponent field to 126 to make mantissa in [0.5,1)
        u32 mant = sign | (126u << 23) | frac;
        f32 m;
        memcpy(&m, &mant, sizeof(m));
        return m;
    }

    // Subnormal numbers: renormalize
    // Multiply by 2^25 to move into normal range
    f32 normalized = x * (1 << 25);
    u32 bits2;
    memcpy(&bits2, &normalized, sizeof(bits2));

    u32 exp2 = (bits2 >> 23) & 0xFF;
    u32 frac2 = bits2 & 0x7FFFFFu;

    e = (i32)exp2 - 126 - 25;

    // force mantissa to [0.5,1)
    u32 mant = sign | (126u << 23) | frac2;
    f32 m;
    memcpy(&m, &mant, sizeof(m));
    return m;
}

}; // namespace flux
