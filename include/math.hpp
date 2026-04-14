#pragma once

#include "defines.hpp"
#include "simd.hpp"

constexpr f64 PI = 3.14159265358979323846264338327950288;
constexpr f64 INV_PI = 1.0 / PI;
constexpr f64 HALF_PI = PI * 0.5;
constexpr f64 TWO_PI = PI * 2.0;
constexpr f64 PHI = 1.61803398874989484820458683436563812;
constexpr f64 LN2 = 0.693147180559945309417232121458176568;
constexpr f64 DEG_TO_RAD = PI / 180.0;
constexpr f64 RAD_TO_DEG = 180.0 / PI;
constexpr f32 EPSILON = 1e-6f;

// clang-format off

struct f16;

template <typename T> struct is_floating_point { static constexpr bool value = false; };
template <> struct is_floating_point<f16> { static constexpr bool value = true; };
template <> struct is_floating_point<f32> { static constexpr bool value = true; };
template <> struct is_floating_point<f64> { static constexpr bool value = true; };
template <typename T> constexpr bool is_floating_point_v = is_floating_point<T>::value;

template <typename T> struct is_integral { static constexpr bool value = false; };
template <> struct is_integral<bool> { static constexpr bool value = true; };
template <> struct is_integral<i8>  { static constexpr bool value = true; };
template <> struct is_integral<i16> { static constexpr bool value = true; };
template <> struct is_integral<i32> { static constexpr bool value = true; };
template <> struct is_integral<i64> { static constexpr bool value = true; };
template <> struct is_integral<u8>  { static constexpr bool value = true; };
template <> struct is_integral<u16> { static constexpr bool value = true; };
template <> struct is_integral<u32> { static constexpr bool value = true; };
template <> struct is_integral<u64> { static constexpr bool value = true; };
template <typename T> constexpr bool is_integral_v = is_integral<T>::value;

template <typename T> constexpr bool is_arithmetic_v = is_floating_point_v<T> || is_integral_v<T>;

template <typename T> concept floating = is_floating_point_v<T>;
template <typename T> concept integral = is_integral_v<T>;
template <typename T> concept arithmetic = is_arithmetic_v<T>;

// clang-format on

namespace flux {

constexpr auto min(auto a, auto b) { return a < b ? a : b; }
constexpr auto max(auto a, auto b) { return a > b ? a : b; }

constexpr auto clamp(auto v, auto lo, auto hi) { return v < lo ? lo : v > hi ? hi : v; }

constexpr auto mix(auto a, auto b, auto t) { return a * (1 - t) + b * t; }

constexpr auto abs(auto x) { return x < 0 ? -x : x; }

constexpr auto copysign(auto magnitude, auto sign) { return sign >= 0 ? abs(magnitude) : -abs(magnitude); }

constexpr auto signbit(auto x) { return x < 0 ? 1 : 0; }

template <floating T> constexpr T remainder(T x, T y) {
    if (y == T(0)) return x - x;
    T quotient = x / y;
    auto rounded = (quotient >= T(0)) ? static_cast<i64>(quotient + T(0.5)) : static_cast<i64>(quotient - T(0.5));
    return x - rounded * y;
}

template <floating T> constexpr T mod(T x, T y) {
    if (y == T(0)) return x - x;
    return x - static_cast<i64>(x / y) * y;
}

constexpr auto remainder(integral auto x, integral auto y) {
    if (y == 0) return decltype(x)(0);
    return x % y;
}

constexpr auto mod(integral auto x, integral auto y) {
    if (y == 0) return decltype(x)(0);
    auto r = x % y;
    return (r < 0 && y > 0) || (r > 0 && y < 0) ? r + y : r;
}

template <floating T> constexpr T radians(T degrees) { return degrees * T(DEG_TO_RAD); }

template <floating T> constexpr T degrees(T radians) { return radians * T(RAD_TO_DEG); }

u32 ceil(f32 x);
u32 floor(f32 x);
f32 fraction_and_exponent(f32 x, i32 &e);

template <floating T> constexpr T log1p_series(T f) {
    T f2 = f * f;
    T f3 = f2 * f;
    T f4 = f3 * f;
    T f5 = f4 * f;
    T f6 = f5 * f;
    T f7 = f6 * f;
    T result = f - f2 / T(2) + f3 / T(3) - f4 / T(4) + f5 / T(5) - f6 / T(6) + f7 / T(7);
    if constexpr (sizeof(T) > 4) {
        T f8 = f7 * f;
        T f9 = f8 * f;
        result += -f8 / T(8) + f9 / T(9);
    }
    return result;
}

// NOTE: log/log2 currently only work for f32 because fraction_and_exponent is
// f32-only. To support f64, provide a f64 fraction_and_exponent overload.

constexpr f32 log(f32 x) {
    if (x < 0.0f) return 0.0f / 0.0f;
    if (x == 0.0f) return -1.0f / 0.0f;
    if (x == 1.0f) return 0.0f;
    if (x == 1.0f / 0.0f) return x;

    i32 e;
    f32 m = fraction_and_exponent(x, e);
    f32 f = m - 1.0f;
    return e * f32(LN2) + log1p_series(f);
}

constexpr f32 log2(f32 x) {
    if (x < 0.0f) return 0.0f / 0.0f;
    if (x == 0.0f) return -1.0f / 0.0f;
    if (x == 1.0f) return 0.0f;
    if (x == 1.0f / 0.0f) return x;

    i32 e;
    f32 m = fraction_and_exponent(x, e);
    f32 f = m - 1.0f;
    return e + log1p_series(f) / f32(LN2);
}

template <floating T> constexpr T accurate_sqrt(T x) {
    if (x < T(0)) return T(-1);
    if (x == T(0)) return T(0);

    T guess = x * T(0.5);
    constexpr u32 iters = sizeof(T) > 4 ? 15 : 10;
    for (u32 i = 0; i < iters; ++i) {
        guess = (guess + x / guess) * T(0.5);
    }
    return guess;
}

template <floating T> constexpr T approximate_sqrt(T x) {
    if (x <= T(0)) return T(0);

    if constexpr (sizeof(T) == 4) {
        f32 half = 0.5f * x;
        i32 i = __builtin_bit_cast(i32, static_cast<f32>(x));
        i = 0x5f3759df - (i >> 1);
        f32 y = __builtin_bit_cast(f32, i);
        y = y * (1.5f - half * y * y);
        y = y * (1.5f - half * y * y);
        return x * y;
    } else {
        f64 half = 0.5 * x;
        i64 i = __builtin_bit_cast(i64, static_cast<f64>(x));
        i = 0x5fe6ec85e7de30daLL - (i >> 1);
        f64 y = __builtin_bit_cast(f64, i);
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        return x * y;
    }
}

template <floating T> constexpr T accurate_inv_sqrt(T x) {
    if (x <= T(0)) return T(-1);

    T guess = T(1) / x;
    constexpr u32 iters = sizeof(T) > 4 ? 15 : 10;
    for (u32 i = 0; i < iters; ++i) {
        guess = guess * (T(1.5) - T(0.5) * x * guess * guess);
    }
    return guess;
}

template <floating T> constexpr T approximate_inv_sqrt(T x) {
    if (x <= T(0)) return T(0);

    if constexpr (sizeof(T) == 4) {
        i32 i = __builtin_bit_cast(i32, static_cast<f32>(x));
        i = 0x5f3759df - (i >> 1);
        f32 y = __builtin_bit_cast(f32, i);
        f32 half = 0.5f * x;
        y = y * (1.5f - half * y * y);
        y = y * (1.5f - half * y * y);
        return y;
    } else {
        i64 i = __builtin_bit_cast(i64, static_cast<f64>(x));
        i = 0x5fe6ec85e7de30daLL - (i >> 1);
        f64 y = __builtin_bit_cast(f64, i);
        f64 half = 0.5 * x;
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        y = y * (1.5 - half * y * y);
        return y;
    }
}

template <arithmetic T> constexpr T pow(T base, u32 exp) {
    if (exp == 0) return T(1);
    if (exp == 1) return base;

    T result = T(1);
    T current = base;
    while (exp > 0) {
        if (exp & 1) result *= current;
        current *= current;
        exp >>= 1;
    }
    return result;
}

template <floating T> constexpr T exp(T x) {
    // e^x via Taylor series: 1 + x + x^2/2! + x^3/3! + ...
    // For large |x|, use range reduction: e^x = 2^k * e^r where r = x - k*ln2

    if (x == T(0)) return T(1);

    // range reduction: find k such that r = x - k*ln2 is in [-0.5*ln2, 0.5*ln2]
    T k_real = x / T(LN2);
    i32 k = (k_real >= T(0)) ? (i32)(k_real + T(0.5)) : (i32)(k_real - T(0.5));
    T r = x - k * T(LN2);

    // Taylor series for e^r (r is small)
    T result = T(1);
    T term = T(1);

    term *= r;
    result += term; // r
    term *= r / T(2);
    result += term; // r^2/2!
    term *= r / T(3);
    result += term; // r^3/3!
    term *= r / T(4);
    result += term; // r^4/4!
    term *= r / T(5);
    result += term; // r^5/5!
    term *= r / T(6);
    result += term; // r^6/6!
    term *= r / T(7);
    result += term; // r^7/7!

    if constexpr (sizeof(T) > 4) {
        term *= r / T(8);
        result += term;
        term *= r / T(9);
        result += term;
        term *= r / T(10);
        result += term;
    }

    // multiply by 2^k
    // Use bit manipulation for f32, iterative for f64
    if (k > 0) {
        for (i32 i = 0; i < k; i++)
            result *= T(2);
    } else if (k < 0) {
        for (i32 i = 0; i > k; i--)
            result *= T(0.5);
    }

    return result;
}

// handles arbitrarily large angles without looping
template <floating T> constexpr T reduce_angle(T x) {
    x = mod(x + T(PI), T(TWO_PI));
    if (x < T(0)) {
        x += T(TWO_PI);
    }
    return x - T(PI);
}

template <floating T> constexpr T sin(T x) {
    x = reduce_angle(x);

    T x2 = x * x;
    T result = x;
    T term = x;

    term *= -x2;
    result += term / T(6); // -x^3/3!
    term *= -x2;
    result += term / T(120); // x^5/5!
    term *= -x2;
    result += term / T(5040); // -x^7/7!
    term *= -x2;
    result += term / T(362880); // x^9/9!

    if constexpr (sizeof(T) > 4) {
        term *= -x2;
        result += term / T(39916800); // -x^11/11!
        term *= -x2;
        result += term / T(6227020800); // x^13/13!
    }

    return result;
}

template <floating T> constexpr T cos(T x) {
    x = reduce_angle(x);

    T x2 = x * x;
    T result = T(1);
    T term = T(1);

    term *= -x2;
    result += term / T(2); // -x^2/2!
    term *= -x2;
    result += term / T(24); // x^4/4!
    term *= -x2;
    result += term / T(720); // -x^6/6!
    term *= -x2;
    result += term / T(40320); // x^8/8!

    if constexpr (sizeof(T) > 4) {
        term *= -x2;
        result += term / T(3628800); // -x^10/10!
        term *= -x2;
        result += term / T(479001600); // x^12/12!
    }

    return result;
}

template <floating T> constexpr T tan(T x) {
    T s = sin(x);
    T c = cos(x);
    constexpr T near_zero = sizeof(T) > 4 ? T(1e-15) : T(1e-7);
    if (abs(c) < near_zero) return (s >= T(0)) ? T(1e30) : T(-1e30);
    return s / c;
}

template <floating T> constexpr T acos(T x); // forward decl

template <floating T> constexpr T asin(T x) {
    if (x < T(-1) || x > T(1)) return T(-1);
    if (x == T(0)) return T(0);
    if (x == T(1)) return T(HALF_PI);
    if (x == T(-1)) return T(-HALF_PI);

    if (abs(x) < T(0.5)) {
        T x2 = x * x;
        T result = x;
        T term = x;

        term *= x2;
        result += term / T(6);
        term *= x2;
        result += T(3) * term / T(40);
        term *= x2;
        result += T(5) * term / T(112);

        if constexpr (sizeof(T) > 4) {
            term *= x2;
            result += T(35) * term / T(1152);
        }

        return result;
    }

    return T(HALF_PI) - acos(x);
}

template <floating T> constexpr T acos(T x) {
    if (x < T(-1) || x > T(1)) return T(-1);
    if (x == T(1)) return T(0);
    if (x == T(-1)) return T(PI);
    if (x == T(0)) return T(HALF_PI);
    return T(HALF_PI) - asin(x);
}

template <floating T> constexpr T atan(T x) {
    if (x == T(0)) return T(0);

    if (abs(x) > T(1)) {
        T result = T(HALF_PI) - atan(T(1) / x);
        return (x < T(0)) ? -result : result;
    }

    T x2 = x * x;
    T result = x;
    T term = x;

    term *= -x2;
    result += term / T(3);
    term *= -x2;
    result += term / T(5);
    term *= -x2;
    result += term / T(7);
    term *= -x2;
    result += term / T(9);

    if constexpr (sizeof(T) > 4) {
        term *= -x2;
        result += term / T(11);
    }

    return result;
}

template <floating T> constexpr T atan2(T y, T x) {
    if (x > T(0)) return atan(y / x);
    if (x < T(0) && y >= T(0)) return atan(y / x) + T(PI);
    if (x < T(0) && y < T(0)) return atan(y / x) - T(PI);
    if (x == T(0) && y > T(0)) return T(HALF_PI);
    if (x == T(0) && y < T(0)) return T(-HALF_PI);
    return T(0);
}

template <floating T> constexpr T asec(T x) {
    if (abs(x) < T(1)) return T(-1);
    return acos(T(1) / x);
}

template <floating T> constexpr T acsc(T x) {
    if (abs(x) < T(1)) return T(-1);
    return asin(T(1) / x);
}

template <floating T> constexpr T acot(T x) {
    if (x == T(0)) return T(HALF_PI);
    return atan(T(1) / x);
}

template <floating T> constexpr T sinh(T x) {
    if (abs(x) < T(1)) {
        T x2 = x * x;
        T result = x;
        T term = x;

        term *= x2;
        result += term / T(6); // x^3/3!
        term *= x2;
        result += term / T(120); // x^5/5!
        term *= x2;
        result += term / T(5040); // x^7/7!

        if constexpr (sizeof(T) > 4) {
            term *= x2;
            result += term / T(362880); // x^9/9!
        }

        return result;
    }

    // For |x| >= 1: sinh(x) = (exp(x) - exp(-x)) / 2
    // Use extended Taylor around 0 with more terms for larger range.
    // This is an approximation; a proper exp() would be better.
    T x2 = x * x;
    T result = x;
    T term = x;

    term *= x2;
    result += term / T(6);
    term *= x2;
    result += term / T(120);
    term *= x2;
    result += term / T(5040);
    term *= x2;
    result += term / T(362880);
    term *= x2;
    result += term / T(39916800);

    if constexpr (sizeof(T) > 4) {
        term *= x2;
        result += term / T(6227020800);
    }

    return result;
}

template <floating T> constexpr T cosh(T x) {
    T x2 = x * x;
    T result = T(1);
    T term = T(1);

    term *= x2;
    result += term / T(2); // x^2/2!
    term *= x2;
    result += term / T(24); // x^4/4!
    term *= x2;
    result += term / T(720); // x^6/6!
    term *= x2;
    result += term / T(40320); // x^8/8!

    if constexpr (sizeof(T) > 4) {
        term *= x2;
        result += term / T(3628800); // x^10/10!
    }

    return result;
}

template <floating T> constexpr T tanh(T x) { return sinh(x) / cosh(x); }

template <floating T> constexpr T asinh(T x) {
    if (abs(x) < T(0.5)) {
        T x2 = x * x;
        T result = x;
        T term = x;

        term *= x2;
        result -= term / T(6);
        term *= x2;
        result += T(3) * term / T(40);

        if constexpr (sizeof(T) > 4) {
            term *= x2;
            result -= T(5) * term / T(112);
        }

        return result;
    }

    // asinh(x) = ln(x + sqrt(x^2 + 1))
    T s = accurate_sqrt(x * x + T(1));
    return log1p_series(x + s - T(1)); // log1p(x + sqrt(x^2+1) - 1)
                                       // NOTE: full precision for f64 requires a proper f64 log() implementation
}

template <floating T> constexpr T acosh(T x) {
    if (x < T(1)) return T(-1);
    // acosh(x) = ln(x + sqrt(x^2 - 1))
    T s = accurate_sqrt(x * x - T(1));
    return log1p_series(x + s - T(1));
}

template <floating T> constexpr T atanh(T x) {
    if (abs(x) >= T(1)) return T(-1);

    T x2 = x * x;
    T result = x;
    T term = x;

    term *= x2;
    result += term / T(3);
    term *= x2;
    result += term / T(5);
    term *= x2;
    result += term / T(7);

    if constexpr (sizeof(T) > 4) {
        term *= x2;
        result += term / T(9);
    }

    return result;
}

} // namespace flux

struct vec3;
struct vec4;
struct rotor3;
struct motor3;
struct transform3;

struct f16 {
    u16 bits = 0;

    constexpr f16() = default;
    constexpr explicit f16(u16 raw) : bits(raw) {}

    constexpr f16(f32 value) : bits(from_f32(value)) {}
    constexpr operator f32() const { return to_f32(bits); }

    constexpr f16 operator-() const { return f16(u16(bits ^ 0x8000)); }

    constexpr f16 operator+(f16 o) const { return f16(f32(*this) + f32(o)); }
    constexpr f16 operator-(f16 o) const { return f16(f32(*this) - f32(o)); }
    constexpr f16 operator*(f16 o) const { return f16(f32(*this) * f32(o)); }
    constexpr f16 operator/(f16 o) const { return f16(f32(*this) / f32(o)); }

    constexpr f16 &operator+=(f16 o) {
        *this = *this + o;
        return *this;
    }
    constexpr f16 &operator-=(f16 o) {
        *this = *this - o;
        return *this;
    }
    constexpr f16 &operator*=(f16 o) {
        *this = *this * o;
        return *this;
    }
    constexpr f16 &operator/=(f16 o) {
        *this = *this / o;
        return *this;
    }

    constexpr bool operator==(f16 o) const { return bits == o.bits; }
    constexpr bool operator!=(f16 o) const { return bits != o.bits; }
    constexpr bool operator<(f16 o) const { return f32(*this) < f32(o); }
    constexpr bool operator>(f16 o) const { return f32(*this) > f32(o); }
    constexpr bool operator<=(f16 o) const { return f32(*this) <= f32(o); }
    constexpr bool operator>=(f16 o) const { return f32(*this) >= f32(o); }

    static constexpr f16 zero() { return f16(u16(0x0000)); }
    static constexpr f16 one() { return f16(u16(0x3C00)); }
    static constexpr f16 max() { return f16(u16(0x7BFF)); }
    static constexpr f16 min() { return f16(u16(0x0400)); }
    static constexpr f16 inf() { return f16(u16(0x7C00)); }
    static constexpr f16 nan() { return f16(u16(0x7E00)); }

  private:
    static constexpr u16 from_f32(f32 value) {
        u32 f = __builtin_bit_cast(u32, value);
        u32 sign = (f >> 16) & 0x8000;
        i32 exp = ((f >> 23) & 0xFF) - 127 + 15;
        u32 mant = (f >> 13) & 0x03FF;

        if (exp <= 0) {
            if (exp < -10) return u16(sign);
            mant = (mant | 0x0400) >> (1 - exp);
            return u16(sign | mant);
        } else if (exp >= 31) {
            if (((f >> 23) & 0xFF) == 255) return u16(sign | 0x7C00 | (mant ? 0x0200 : 0));
            return u16(sign | 0x7C00);
        }
        return u16(sign | (exp << 10) | mant);
    }

    static constexpr f32 to_f32(u16 h) {
        u32 sign = (h & 0x8000) << 16;
        u32 exp = (h >> 10) & 0x1F;
        u32 mant = h & 0x03FF;

        u32 f;
        if (exp == 0) {
            if (mant == 0) {
                f = sign;
            } else {
                exp = 1;
                while ((mant & 0x0400) == 0) {
                    mant <<= 1;
                    exp--;
                }
                mant &= 0x03FF;
                f = sign | ((exp + 127 - 15) << 23) | (mant << 13);
            }
        } else if (exp == 31) {
            f = sign | 0x7F800000 | (mant << 13);
        } else {
            f = sign | ((exp + 127 - 15) << 23) | (mant << 13);
        }
        return __builtin_bit_cast(f32, f);
    }
};

constexpr f16 f16_min = f16::min();
constexpr f16 f16_max = f16::max();
constexpr f16 f16_inf = f16::inf();
constexpr f16 f16_nan = f16::nan();

struct vec2 {
    f32 x, y;

    static inline constexpr vec2 zero() { return {0, 0}; }
    static inline constexpr vec2 one() { return {1, 1}; }
    static inline constexpr vec2 splat(f32 v) { return {v, v}; }

    static constexpr vec2 min(const vec2 &a, const vec2 &b) { return {flux::min(a.x, b.x), flux::min(a.y, b.y)}; }
    static constexpr vec2 max(const vec2 &a, const vec2 &b) { return {flux::max(a.x, b.x), flux::max(a.y, b.y)}; }

    constexpr vec2 operator+(f32 s) const { return {x + s, y + s}; }
    constexpr vec2 operator+(const vec2 &v) const { return {x + v.x, y + v.y}; }
    constexpr void operator+=(f32 s) {
        x += s;
        y += s;
    }
    constexpr void operator+=(const vec2 &v) {
        x += v.x;
        y += v.y;
    }

    constexpr vec2 operator-(f32 s) const { return {x - s, y - s}; }
    constexpr vec2 operator-(const vec2 &v) const { return {x - v.x, y - v.y}; }
    constexpr void operator-=(f32 s) {
        x -= s;
        y -= s;
    }
    constexpr void operator-=(const vec2 &v) {
        x -= v.x;
        y -= v.y;
    }

    constexpr vec2 operator*(f32 s) const { return {x * s, y * s}; }
    constexpr vec2 operator*(const vec2 &v) const { return {x * v.x, y * v.y}; }
    constexpr void operator*=(f32 s) {
        x *= s;
        y *= s;
    }
    constexpr void operator*=(const vec2 &v) {
        x *= v.x;
        y *= v.y;
    }

    constexpr vec2 operator/(f32 s) const { return {x / s, y / s}; }
    constexpr vec2 operator/(const vec2 &v) const { return {x / v.x, y / v.y}; }
    constexpr void operator/=(f32 s) {
        x /= s;
        y /= s;
    }
    constexpr void operator/=(const vec2 &v) {
        x /= v.x;
        y /= v.y;
    }

    constexpr f32 &operator[](u32 i) { return (&x)[i]; }
    constexpr f32 operator[](u32 i) const { return (&x)[i]; }

    constexpr vec3 extend(f32 z) const;

    constexpr f32 dot(const vec2 &v) const { return x * v.x + y * v.y; }
    constexpr f32 perp_dot(const vec2 &v) const { return x * v.y - y * v.x; }
    constexpr f32 length_squared() const { return x * x + y * y; }
    constexpr f32 length() const { return flux::approximate_sqrt(length_squared()); }

    constexpr vec2 normalize() const {
        f32 len = length();
        if (len < EPSILON) return vec2::zero();
        f32 inv = 1.0f / len;
        return {x * inv, y * inv};
    }
};

struct vec3 {
    union {
        struct {
            f32 x, y, z;
        };
        struct {
            f32 r, g, b;
        };
    };

    static constexpr vec3 zero() { return {0, 0, 0}; }
    static constexpr vec3 one() { return {1, 1, 1}; }
    static constexpr vec3 x_axis() { return {1, 0, 0}; }
    static constexpr vec3 y_axis() { return {0, 1, 0}; }
    static constexpr vec3 z_axis() { return {0, 0, 1}; }
    static constexpr vec3 splat(f32 v) { return {v, v, v}; }

    static constexpr vec3 min(const vec3 &a, const vec3 &b) { return {flux::min(a.x, b.x), flux::min(a.y, b.y), flux::min(a.z, b.z)}; }
    static constexpr vec3 max(const vec3 &a, const vec3 &b) { return {flux::max(a.x, b.x), flux::max(a.y, b.y), flux::max(a.z, b.z)}; }

    f32 &operator[](usize index);
    f32 operator[](usize index) const;

    constexpr bool operator==(const vec3 &o) const { return x == o.x && y == o.y && z == o.z; }

    constexpr bool operator!=(const vec3 &o) const { return x != o.x || y != o.y || z != o.z; }

    constexpr vec3 operator+(f32 s) const { return {x + s, y + s, z + s}; }
    constexpr vec3 operator+(const vec3 &v) const { return {x + v.x, y + v.y, z + v.z}; }
    constexpr void operator+=(f32 s) {
        x += s;
        y += s;
        z += s;
    }
    constexpr void operator+=(const vec3 &v) {
        x += v.x;
        y += v.y;
        z += v.z;
    }

    constexpr vec3 operator-(f32 s) const { return {x - s, y - s, z - s}; }
    constexpr vec3 operator-(const vec3 &v) const { return {x - v.x, y - v.y, z - v.z}; }
    constexpr void operator-=(f32 s) {
        x -= s;
        y -= s;
        z -= s;
    }
    constexpr void operator-=(const vec3 &v) {
        x -= v.x;
        y -= v.y;
        z -= v.z;
    }

    constexpr vec3 operator*(f32 s) const { return {x * s, y * s, z * s}; }
    constexpr vec3 operator*(const vec3 &v) const { return {x * v.x, y * v.y, z * v.z}; }
    constexpr void operator*=(f32 s) {
        x *= s;
        y *= s;
        z *= s;
    }
    constexpr void operator*=(const vec3 &v) {
        x *= v.x;
        y *= v.y;
        z *= v.z;
    }

    constexpr vec3 operator/(f32 s) const { return {x / s, y / s, z / s}; }
    constexpr vec3 operator/(const vec3 &v) const { return {x / v.x, y / v.y, z / v.z}; }
    constexpr void operator/=(f32 s) {
        x /= s;
        y /= s;
        z /= s;
    }
    constexpr void operator/=(const vec3 &v) {
        x /= v.x;
        y /= v.y;
        z /= v.z;
    }

    constexpr vec3 operator-() const { return {-x, -y, -z}; }

    constexpr f32 &operator[](u32 i) { return (&x)[i]; }
    constexpr f32 operator[](u32 i) const { return (&x)[i]; }

    vec2 truncate() const;
    vec4 extend(f32 value = 0.0f) const;

    f32 dot(const vec3 &v) const;
    vec3 cross(const vec3 &v) const;
    f32 length_squared() const;
    f32 length() const;
    vec3 normalize() const;
};

constexpr vec3 vec2::extend(f32 z) const { return {x, y, z}; }

struct alignas(16) vec4 {
    union {
        struct {
            f32 x, y, z, w;
        };
        struct {
            f32 r, g, b, a;
        };
        f32x4 simd;
    };

    vec4() = default;
    constexpr vec4(f32 x, f32 y, f32 z, f32 w) : x(x), y(y), z(z), w(w) {}
    constexpr vec4(f32x4 simd) : simd(simd) {}

    static constexpr vec4 zero() { return {0, 0, 0, 0}; }
    static constexpr vec4 one() { return {1, 1, 1, 1}; }
    static constexpr vec4 x_axis() { return {1, 0, 0, 0}; }
    static constexpr vec4 y_axis() { return {0, 1, 0, 0}; }
    static constexpr vec4 z_axis() { return {0, 0, 1, 0}; }
    static constexpr vec4 w_axis() { return {0, 0, 0, 1}; }
    static constexpr vec4 splat(f32 v) { return {v, v, v, v}; }

    static constexpr vec4 min(const vec4 &a, const vec4 &b) {
        return {flux::min(a.x, b.x), flux::min(a.y, b.y), flux::min(a.z, b.z), flux::min(a.w, b.w)};
    }
    static constexpr vec4 max(const vec4 &a, const vec4 &b) {
        return {flux::max(a.x, b.x), flux::max(a.y, b.y), flux::max(a.z, b.z), flux::max(a.w, b.w)};
    }

    vec4 operator+(f32 s) const;
    vec4 operator+(const vec4 &v) const;
    void operator+=(f32 s);
    void operator+=(const vec4 &v);

    vec4 operator-(f32 s) const;
    vec4 operator-(const vec4 &v) const;
    void operator-=(f32 s);
    void operator-=(const vec4 &v);

    vec4 operator*(f32 s) const;
    vec4 operator*(const vec4 &v) const;
    void operator*=(f32 s);
    void operator*=(const vec4 &v);

    vec4 operator/(f32 s) const;
    vec4 operator/(const vec4 &v) const;
    void operator/=(f32 s);
    void operator/=(const vec4 &v);

    constexpr f32 &operator[](u32 i) { return (&x)[i]; }
    constexpr f32 operator[](u32 i) const { return (&x)[i]; }

    vec3 truncate() const;

    f32 dot(const vec4 &v) const;
    f32 length_squared() const;
    f32 length() const;
    vec4 normalize() const;
    vec4 transform_vector(const vec4 &v) const;
};

struct mat3 {
    union {
        struct {
            f32 m00, m01, m02;
            f32 m10, m11, m12;
            f32 m20, m21, m22;
        };
        f32 m[9];
        f32 cols[3][3];
    };

    vec3 operator*(const vec3 &v) const;
    void operator*=(const vec3 &v);

    vec3 &operator[](usize index);
    const vec3 &operator[](usize index) const;
};

struct mat4 {
    union {
        struct {
            f32 m00, m01, m02, m03;
            f32 m10, m11, m12, m13;
            f32 m20, m21, m22, m23;
            f32 m30, m31, m32, m33;
        };
        f32 m[16];
        f32 cols[4][4];
        f32x16 simd;
        f32x4 simd_rows[4];
    };

    static inline constexpr mat4 identity() {
        return {
            1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f,
        };
    }

    static inline constexpr mat4 zero() {
        return {
            0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
        };
    }

    static mat4 looking_at(const vec3 &eye, const vec3 &center, const vec3 &up);
    static mat4 translation(const vec3 &translation);
    static mat4 translation(f32 x, f32 y, f32 z);
    static mat4 perspective(f32 fov_y, f32 aspect, f32 near_z, f32 far_z);
    static mat4 orthographic(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z);
    static mat4 perspective_gl(f32 fov_y, f32 aspect, f32 near_z, f32 far_z);
    static mat4 orthographic_gl(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z);

    mat4 operator*(const mat4 &m) const;
    void operator*=(const mat4 &m);
    mat4 operator*(f32 scalar) const;
    void operator*=(f32 scalar);

    vec4 column(int index) const;
    vec4 row(int index) const;

    mat4 transpose() const;
    f32 determinant() const;
    mat4 inverse() const;

    mat4 translate(const vec3 &translation);

    mat4 scale(const vec3 &scale);
    mat4 scale(f32 scalar);

    mat4 rotate(const rotor3 &r);
    mat4 rotate_matrix_x(f32 angle);
    mat4 rotate_matrix_y(f32 angle);
    mat4 rotate_matrix_z(f32 angle);
    mat4 rotate(f32 angle, const vec3 &axis);

    mat4 orthographic_projection(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z);
    mat4 perspective_projection(f32 fov_y, f32 aspect, f32 near_z, f32 far_z);

    vec4 transform_vec4(const vec4 &vec) const;
    vec3 transform_point(const vec3 &point) const;
    vec3 transform_direction(const vec3 &dir) const;
};

struct rotor2 {
    f32 scalar, bivector;

    static constexpr rotor2 identity() { return {.scalar = 1, .bivector = 0}; }

    static rotor2 from_angle(f32 angle);
    rotor2 operator*(const rotor2 &other) const;
    vec2 rotate_vector(const vec2 &v) const;
};

struct rotor3 {
    f32 scalar;
    f32 e23;
    f32 e31;
    f32 e12;

    static constexpr rotor3 identity() { return {1.0f, 0.0f, 0.0f, 0.0f}; }

    static rotor3 from_axis_angle(const vec3 &axis, f32 angle);
    static rotor3 from_euler(f32 pitch, f32 yaw, f32 roll);
    static rotor3 from_vectors(const vec3 &from, const vec3 &to);

    static rotor3 slerp(const rotor3 &from, const rotor3 &to, f32 t);
    void slerp(const rotor3 &to, f32 t);

    constexpr rotor3 operator*(const rotor3 &o) const {
        return {
            scalar * o.scalar - e23 * o.e23 - e31 * o.e31 - e12 * o.e12,
            scalar * o.e23 + e23 * o.scalar + e31 * o.e12 - e12 * o.e31,
            scalar * o.e31 + e31 * o.scalar + e12 * o.e23 - e23 * o.e12,
            scalar * o.e12 + e12 * o.scalar + e23 * o.e31 - e31 * o.e23,
        };
    }

    constexpr void operator*=(const rotor3 &o) { *this = *this * o; }

    rotor3 normalize() const;
    rotor3 reverse() const;
    rotor3 inverse() const;

    f32 length_squared() const;
    f32 length() const;

    mat3 to_rotation_matrix() const;
    mat4 to_matrix() const;

    vec3 apply(const vec3 &v) const;
    vec3 to_euler() const;
};

// struct transform2 {
//     vec2 position;
//     rot2 rotation;
//     vec2 scale;

//     static constexpr transform2 identity() {
//         return {vec2::zero(), rot2::identity(), vec2::one()};
//     }
// };

// motor = rotor + dual part (translation encoded in the dual bivector)
struct motor3 {
    // rotor part (grade 0,2)
    f32 s;
    f32 e23;
    f32 e31;
    f32 e12;

    f32 d0; // e0123 pseudoscalar part
    f32 dx; // e01
    f32 dy; // e02
    f32 dz; // e03

    static constexpr motor3 identity() { return {1, 0, 0, 0, 0, 0, 0, 0}; }

    static motor3 from(const rotor3 &r);
    static motor3 from(const vec3 t);
    static motor3 from(const rotor3 &r, const vec3 &t);

    static motor3 slerp(const motor3 &from, const motor3 &to, f32 t);

    motor3 operator*(const motor3 &o) const;
    void operator*=(const motor3 &o);

    motor3 normalize() const;
    motor3 reverse() const;

    vec3 apply_point(const vec3 &p) const;
    vec3 apply_direction(const vec3 &d) const;

    rotor3 get_rotation() const;
    vec3 get_translation() const;

    mat4 to_matrix() const;
};

struct transform3 {
    vec3 position;
    rotor3 rotation;
    vec3 scale;

    static constexpr transform3 identity() { return {vec3::zero(), rotor3::identity(), vec3::one()}; }

    constexpr transform3 operator*(transform3 &other) const {
        return {
            .position = position * other.position,
            .rotation = rotation * other.rotation,
            .scale = scale * other.scale,
        };
    }

    void operator*=(transform3 &other) {
        position *= other.position;
        rotation *= other.rotation;
        scale *= other.scale;
    }

    mat4 to_matrix() const;
};
