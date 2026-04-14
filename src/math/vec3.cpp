#include "math.hpp"

using namespace flux;

f32 &vec3::operator[](usize index) {
    switch (index) {
    case 0:
        return x;
    case 1:
        return y;
    case 2:
        return z;
    default:
        return x;
    }
}

f32 vec3::operator[](usize index) const {
    switch (index) {
    case 0:
        return x;
    case 1:
        return y;
    case 2:
        return z;
    default:
        return x;
    }
}

vec2 vec3::truncate() const {
    return {x, y};
}

vec4 vec3::extend(f32 w) const {
    return {x, y, z, w};
}

f32 vec3::dot(const vec3 &v) const {
    return x * v.x + y * v.y + z * v.z;
}

vec3 vec3::cross(const vec3 &v) const {
    return {
        y * v.z - z * v.y,
        z * v.x - x * v.z,
        x * v.y - y * v.x,
    };
}

f32 vec3::length_squared() const {
    return x * x + y * y + z * z;
}

f32 vec3::length() const {
    return approximate_sqrt(length_squared());
}

vec3 vec3::normalize() const {
    f32 len = length();
    if (len < EPSILON) {
        return vec3::zero(); // Return zero vector if length is nearly zero
    }
    f32 inv_len = 1.0f / len;
    return {x * inv_len, y * inv_len, z * inv_len};
}
