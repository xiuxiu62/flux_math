#include "math.hpp"

using namespace flux;

vec4 vec4::operator+(const f32 s) const {
    return simd + s;
}

vec4 vec4::operator+(const vec4 &v) const {
    return simd + v.simd;
}

void vec4::operator+=(const f32 s) {
    simd += s;
}

void vec4::operator+=(const vec4 &v) {
    simd += v.simd;
}

vec4 vec4::operator-(const f32 s) const {
    return simd - s;
}

vec4 vec4::operator-(const vec4 &v) const {
    return simd - v.simd;
}

void vec4::operator-=(const f32 s) {
    simd -= s;
}

void vec4::operator-=(const vec4 &v) {
    simd -= v.simd;
}

vec4 vec4::operator*(const f32 s) const {
    return simd * s;
}

vec4 vec4::operator*(const vec4 &v) const {
    return simd * v.simd;
}

void vec4::operator*=(const f32 s) {
    simd *= s;
}

void vec4::operator*=(const vec4 &v) {
    simd *= v.simd;
}

vec4 vec4::operator/(const f32 s) const {
    return simd / s;
}

vec4 vec4::operator/(const vec4 &v) const {
    return simd / v.simd;
}

void vec4::operator/=(const f32 s) {
    simd /= s;
}

void vec4::operator/=(const vec4 &v) {
    simd /= v.simd;
}

vec3 vec4::truncate() const {
    return {x, y, z};
}

f32 vec4::dot(const vec4 &v) const {
    return simd.dot(v.simd);
}

f32 vec4::length_squared() const {
    return simd.length_squared();
}

f32 vec4::length() const {
    return simd.length();
}

vec4 vec4::normalize() const {
    return simd.normalize();
}
