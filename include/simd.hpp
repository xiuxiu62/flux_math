#pragma once

#include "defines.hpp"

void f32x4_add(const f32 *a, const f32 *b, f32 *result);
void f32x4_sub(const f32 *a, const f32 *b, f32 *result);
void f32x4_mul(const f32 *a, const f32 *b, f32 *result);
void f32x4_div(const f32 *a, const f32 *b, f32 *result);

void f32x4_add_scalar(const f32 *a, f32 scalar, f32 *result);
void f32x4_sub_scalar(const f32 *a, f32 scalar, f32 *result);
void f32x4_mul_scalar(const f32 *a, f32 scalar, f32 *result);
void f32x4_div_scalar(const f32 *a, f32 scalar, f32 *result);

void f32x4_dot(const f32 *a, const f32 *b, f32 *result);
f32 f32x4_length_squared(const f32 *a);
f32 f32x4_length(const f32 *a);
void f32x4_normalize(const f32 *a, f32 *result);

void f32x16_mul(const f32 *a, const f32 *b, f32 *result);
void f32x16_transpose(const f32 *a, f32 *result);
void f32x16_transform_f32x4(const f32 *mat, const f32 *vec, f32 *result);

struct alignas(16) f32x4 {
    f32 data[4];

    f32x4() = default;
    constexpr f32x4(f32 x, f32 y, f32 z, f32 w) : data{x, y, z, w} {
    }
    constexpr f32x4(f32 splat) : data{splat, splat, splat, splat} {
    }

    static constexpr f32x4 splat(f32 value) {
        return f32x4(value);
    }

    f32x4 add(const f32x4 &other) const;
    f32x4 sub(const f32x4 &other) const;
    f32x4 mul(const f32x4 &other) const;
    f32x4 div(const f32x4 &other) const;

    f32x4 add_scalar(f32 scalar) const;
    f32x4 sub_scalar(f32 scalar) const;
    f32x4 mul_scalar(f32 scalar) const;
    f32x4 div_scalar(f32 scalar) const;

    f32 dot(const f32x4 &other) const;
    f32 length_squared() const;
    f32 length() const;
    f32x4 normalize() const;

    f32x4 operator+(const f32x4 &other) const;
    f32x4 operator-(const f32x4 &other) const;
    f32x4 operator*(const f32x4 &other) const;
    f32x4 operator/(const f32x4 &other) const;

    f32x4 operator+(f32 scalar) const;
    f32x4 operator-(f32 scalar) const;
    f32x4 operator*(f32 scalar) const;
    f32x4 operator/(f32 scalar) const;

    void operator+=(const f32x4 &other);
    void operator-=(const f32x4 &other);
    void operator*=(const f32x4 &other);
    void operator/=(const f32x4 &other);

    void operator+=(f32 scalar);
    void operator-=(f32 scalar);
    void operator*=(f32 scalar);
    void operator/=(f32 scalar);

    f32 &operator[](int i);
    const f32 &operator[](int i) const;
};

struct alignas(16) f32x16 {
    f32 data[16]; // Column-major storage

    f32x16() = default;
    constexpr f32x16(f32x4 x, f32x4 y, f32x4 z, f32x4 w) {
        (f32x4) data[0] = x;
        (f32x4) data[4] = y;
        (f32x4) data[8] = z;
        (f32x4) data[12] = w;
    }
    constexpr f32x16(f32 splat)
        : data{splat, splat, splat, splat, splat, splat, splat, splat,
               splat, splat, splat, splat, splat, splat, splat, splat} {
    }

    f32x16 mul(const f32x16 &other) const;
    f32x16 transpose() const;
    f32x4 transform_f32x4(const f32x4 &vec) const;

    f32x16 operator*(const f32x16 &other) const;
    void operator*=(const f32x16 &other);

    f32x4 column(int i) const;
    void set_column(int i, const f32x4 &col);
};
