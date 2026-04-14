#include "math.hpp"

rotor3 rotor3::from_axis_angle(const vec3 &axis, f32 angle) {
    f32 half = angle * 0.5f;
    f32 s = flux::sin(half);
    f32 c = flux::cos(half);
    // rotor = cos(θ/2) - sin(θ/2) * bivector
    // bivector for axis (x,y,z) is x*e23 + y*e31 + z*e12
    vec3 a = axis.normalize();
    return {c, -s * a.x, -s * a.y, -s * a.z};
}

rotor3 rotor3::from_euler(f32 pitch, f32 yaw, f32 roll) {
    // pitch around X, yaw around Y, roll around Z
    rotor3 rx = from_axis_angle({1, 0, 0}, pitch);
    rotor3 ry = from_axis_angle({0, 1, 0}, yaw);
    rotor3 rz = from_axis_angle({0, 0, 1}, roll);
    return ry * rx * rz;
}

rotor3 rotor3::from_vectors(const vec3 &from, const vec3 &to) {
    // rotor that rotates 'from' to 'to'
    // R = 1 + to*from (geometric product of vectors gives scalar + bivector)
    // then normalize
    vec3 a = from.normalize();
    vec3 b = to.normalize();

    f32 dot = a.dot(b);

    if (dot > 0.9999f) return identity();

    if (dot < -0.9999f) {
        // 180 degree rotation — pick a perpendicular axis
        vec3 perp = (flux::abs(a.x) < 0.9f) ? vec3{1, 0, 0} : vec3{0, 1, 0};
        vec3 axis = a.cross(perp).normalize();
        return from_axis_angle(axis, PI);
    }

    // R = 1 + b*a (unnormalized)
    // scalar part of b*a = b·a = dot
    // bivector part of b*a = b∧a = cross(a,b) mapped to bivectors
    vec3 cross = a.cross(b);
    rotor3 r = {
        1.0f + dot,
        cross.x, // e23
        cross.y, // e31
        cross.z, // e12
    };
    return r.normalize();
}

rotor3 rotor3::slerp(const rotor3 &from, const rotor3 &to, f32 t) {
    f32 dot = from.scalar * to.scalar + from.e23 * to.e23 + from.e31 * to.e31 + from.e12 * to.e12;

    rotor3 target = to;
    if (dot < 0.0f) {
        target = {-to.scalar, -to.e23, -to.e31, -to.e12};
        dot = -dot;
    }

    if (dot > 0.9995f) {
        // close enough — lerp and normalize
        rotor3 r = {
            from.scalar + t * (target.scalar - from.scalar),
            from.e23 + t * (target.e23 - from.e23),
            from.e31 + t * (target.e31 - from.e31),
            from.e12 + t * (target.e12 - from.e12),
        };
        return r.normalize();
    }

    f32 theta = flux::acos(dot);
    f32 sin_theta = flux::sin(theta);
    f32 wa = flux::sin((1.0f - t) * theta) / sin_theta;
    f32 wb = flux::sin(t * theta) / sin_theta;

    return {
        wa * from.scalar + wb * target.scalar,
        wa * from.e23 + wb * target.e23,
        wa * from.e31 + wb * target.e31,
        wa * from.e12 + wb * target.e12,
    };
}

void rotor3::slerp(const rotor3 &to, f32 t) {
    *this = slerp(*this, to, t);
}

rotor3 rotor3::normalize() const {
    f32 len = length();
    if (len < EPSILON) return identity();
    f32 inv = 1.0f / len;
    return {scalar * inv, e23 * inv, e31 * inv, e12 * inv};
}

rotor3 rotor3::reverse() const {
    // reverse of a rotor negates the bivector part
    return {scalar, -e23, -e31, -e12};
}

rotor3 rotor3::inverse() const {
    // for unit rotors, inverse == reverse
    // for non-unit: reverse / length_squared
    f32 len_sq = length_squared();
    if (len_sq < EPSILON) return identity();
    f32 inv = 1.0f / len_sq;
    return {scalar * inv, -e23 * inv, -e31 * inv, -e12 * inv};
}

f32 rotor3::length_squared() const {
    return scalar * scalar + e23 * e23 + e31 * e31 + e12 * e12;
}

f32 rotor3::length() const {
    return flux::approximate_sqrt(length_squared());
}

vec3 rotor3::apply(const vec3 &v) const {
    // sandwich product: R v R†
    // expand: v' = R v reverse(R)
    // for a rotor R = s + B where B = b23*e23 + b31*e31 + b12*e12

    f32 s = scalar;
    f32 b23 = e23, b31 = e31, b12 = e12;

    // precompute common terms
    f32 s2 = s * s;
    f32 b23_2 = b23 * b23;
    f32 b31_2 = b31 * b31;
    f32 b12_2 = b12 * b12;

    f32 sb23 = s * b23;
    f32 sb31 = s * b31;
    f32 sb12 = s * b12;

    f32 b23_b31 = b23 * b31;
    f32 b23_b12 = b23 * b12;
    f32 b31_b12 = b31 * b12;

    return {
        v.x * (s2 + b23_2 - b31_2 - b12_2) + v.y * 2.0f * (b23_b31 - sb12) + v.z * 2.0f * (b23_b12 + sb31),

        v.x * 2.0f * (b23_b31 + sb12) + v.y * (s2 - b23_2 + b31_2 - b12_2) + v.z * 2.0f * (b31_b12 - sb23),

        v.x * 2.0f * (b23_b12 - sb31) + v.y * 2.0f * (b31_b12 + sb23) + v.z * (s2 - b23_2 - b31_2 + b12_2),
    };
}

vec3 rotor3::to_euler() const {
    rotor3 rn = normalize();

    f32 s = rn.scalar;
    f32 bx = rn.e23;
    f32 by = rn.e31;
    f32 bz = rn.e12;

    // pitch (x-axis rotation)
    f32 sinp = 2.0f * (s * bx + by * bz);
    f32 pitch;
    if (flux::abs(sinp) >= 1.0f) {
        pitch = flux::copysign(f32(HALF_PI), sinp);
    } else {
        pitch = flux::asin(sinp);
    }

    // yaw (y-axis rotation)
    f32 siny_cosp = 2.0f * (s * by - bx * bz);
    f32 cosy_cosp = 1.0f - 2.0f * (bx * bx + by * by);
    f32 yaw = flux::atan2(siny_cosp, cosy_cosp);

    // roll (z-axis rotation)
    f32 sinr_cosp = 2.0f * (s * bz - bx * by);
    f32 cosr_cosp = 1.0f - 2.0f * (bx * bx + bz * bz);
    f32 roll = flux::atan2(sinr_cosp, cosr_cosp);

    return {pitch, yaw, roll};
}

mat3 rotor3::to_rotation_matrix() const {
    f32 s = scalar;
    f32 b23 = e23, b31 = e31, b12 = e12;

    f32 s2 = s * s;
    f32 b23_2 = b23 * b23;
    f32 b31_2 = b31 * b31;
    f32 b12_2 = b12 * b12;

    f32 sb23 = s * b23;
    f32 sb31 = s * b31;
    f32 sb12 = s * b12;

    f32 b23_b31 = b23 * b31;
    f32 b23_b12 = b23 * b12;
    f32 b31_b12 = b31 * b12;

    return {
        s2 + b23_2 - b31_2 - b12_2, 2.0f * (b23_b31 + sb12),    2.0f * (b23_b12 - sb31),
        2.0f * (b23_b31 - sb12),    s2 - b23_2 + b31_2 - b12_2, 2.0f * (b31_b12 + sb23),
        2.0f * (b23_b12 + sb31),    2.0f * (b31_b12 - sb23),    s2 - b23_2 - b31_2 + b12_2,
    };
}

mat4 rotor3::to_matrix() const {
    mat3 m3 = to_rotation_matrix();
    return {
        m3.m00, m3.m01, m3.m02, 0.0f, m3.m10, m3.m11, m3.m12, 0.0f,
        m3.m20, m3.m21, m3.m22, 0.0f, 0.0f,   0.0f,   0.0f,   1.0f,
    };
}
