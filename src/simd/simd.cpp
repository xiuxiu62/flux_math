#include "simd.hpp"

// Operations using assembly functions
f32x4 f32x4::add(const f32x4 &other) const {
    f32x4 result;
    f32x4_add(data, other.data, result.data);
    return result;
}

f32x4 f32x4::sub(const f32x4 &other) const {
    f32x4 result;
    f32x4_sub(data, other.data, result.data);
    return result;
}

f32x4 f32x4::mul(const f32x4 &other) const {
    f32x4 result;
    f32x4_mul(data, other.data, result.data);
    return result;
}

f32x4 f32x4::div(const f32x4 &other) const {
    f32x4 result;
    f32x4_div(data, other.data, result.data);
    return result;
}

f32x4 f32x4::add_scalar(f32 scalar) const {
    f32x4 result;
    f32x4_add_scalar(data, scalar, result.data);
    return result;
}

f32x4 f32x4::sub_scalar(f32 scalar) const {
    f32x4 result;
    f32x4_sub_scalar(data, scalar, result.data);
    return result;
}

f32x4 f32x4::mul_scalar(f32 scalar) const {
    f32x4 result;
    f32x4_mul_scalar(data, scalar, result.data);
    return result;
}

f32x4 f32x4::div_scalar(f32 scalar) const {
    f32x4 result;
    f32x4_div_scalar(data, scalar, result.data);
    return result;
}

f32 f32x4::dot(const f32x4 &other) const {
    f32 result;
    f32x4_dot(data, other.data, &result);
    return result;
}

f32 f32x4::length_squared() const {
    return f32x4_length_squared(data);
}

f32 f32x4::length() const {
    return f32x4_length(data);
}

f32x4 f32x4::normalize() const {
    f32x4 result;
    f32x4_normalize(data, result.data);
    return result;
}

// Operator overloads for convenience
f32x4 f32x4::operator+(const f32x4 &other) const {
    return add(other);
}
f32x4 f32x4::operator-(const f32x4 &other) const {
    return sub(other);
}
f32x4 f32x4::operator*(const f32x4 &other) const {
    return mul(other);
}
f32x4 f32x4::operator/(const f32x4 &other) const {
    return div(other);
}

f32x4 f32x4::operator+(f32 scalar) const {
    return add_scalar(scalar);
}

f32x4 f32x4::operator-(f32 scalar) const {
    return sub_scalar(scalar);
}

f32x4 f32x4::operator*(f32 scalar) const {
    return mul_scalar(scalar);
}

f32x4 f32x4::operator/(f32 scalar) const {
    return div_scalar(scalar);
}

void f32x4::operator+=(const f32x4 &other) {
    *this = add(other);
}

void f32x4::operator-=(const f32x4 &other) {
    *this = sub(other);
}

void f32x4::operator*=(const f32x4 &other) {
    *this = mul(other);
}

void f32x4::operator/=(const f32x4 &other) {
    *this = div(other);
}

void f32x4::operator+=(f32 scalar) {
    *this = add_scalar(scalar);
}

void f32x4::operator-=(f32 scalar) {
    *this = sub_scalar(scalar);
}

void f32x4::operator*=(f32 scalar) {
    *this = mul_scalar(scalar);
}

void f32x4::operator/=(f32 scalar) {
    *this = div_scalar(scalar);
}

// Element access
f32 &f32x4::operator[](int i) {
    return data[i];
}

const f32 &f32x4::operator[](int i) const {
    return data[i];
}

f32x16 f32x16::mul(const f32x16 &other) const {
    f32x16 result;
    f32x16_mul(data, other.data, result.data);
    return result;
}

f32x16 f32x16::transpose() const {
    f32x16 result;
    f32x16_transpose(data, result.data);
    return result;
}

f32x4 f32x16::transform_f32x4(const f32x4 &vec) const {
    f32x4 result;
    f32x16_transform_f32x4(data, vec.data, result.data);
    return result;
}

f32x16 f32x16::operator*(const f32x16 &other) const {
    return mul(other);
}

void f32x16::operator*=(const f32x16 &other) {
    *this = mul(other);
}

f32x4 f32x16::column(int i) const {
    return f32x4(data[i * 4], data[i * 4 + 1], data[i * 4 + 2], data[i * 4 + 3]);
}

void f32x16::set_column(int i, const f32x4 &col) {
    data[i * 4] = col[0];
    data[i * 4 + 1] = col[1];
    data[i * 4 + 2] = col[2];
    data[i * 4 + 3] = col[3];
}
