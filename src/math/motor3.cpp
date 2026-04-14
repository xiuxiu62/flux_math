#include "math.hpp"

motor3 motor3::from(const rotor3 &r) {
    return {r.scalar, r.e23, r.e31, r.e12, 0, 0, 0, 0};
}

motor3 motor3::from(const vec3 t) {
    return {1, 0, 0, 0, 0, -t.x * 0.5f, -t.y * 0.5f, -t.z * 0.5f};
}

motor3 motor3::from(const rotor3 &r, const vec3 &t) {
    // M = T * R where T = 1 + (t/2) dual, R = rotor
    // dual part = (t/2) * R
    f32 hx = -t.x * 0.5f;
    f32 hy = -t.y * 0.5f;
    f32 hz = -t.z * 0.5f;

    return {
        .s = r.scalar,
        .e23 = r.e23,
        .e31 = r.e31,
        .e12 = r.e12,
        .d0 = -(hx * r.e23 + hy * r.e31 + hz * r.e12),
        .dx = hx * r.scalar + hy * r.e12 - hz * r.e31,
        .dy = hy * r.scalar + hz * r.e23 - hx * r.e12,
        .dz = hz * r.scalar + hx * r.e31 - hy * r.e23,
    };
}

motor3 motor3::slerp(const motor3 &from, const motor3 &to, f32 t) {
    // logarithmic interpolation: exp(t * log(to * reverse(from))) * from
    motor3 diff = to * from.reverse();
    motor3 n = diff.normalize();

    // extract screw parameters from the motor
    f32 cos_half = n.s;
    if (cos_half < 0.0f) {
        // flip to take short path
        n = {-n.s, -n.e23, -n.e31, -n.e12, -n.d0, -n.dx, -n.dy, -n.dz};
        cos_half = -cos_half;
    }

    // near-identity: linear approximation
    if (cos_half > 1.0f - EPSILON) {
        return motor3{
            flux::mix(from.s, to.s, t),     flux::mix(from.e23, to.e23, t), flux::mix(from.e31, to.e31, t),
            flux::mix(from.e12, to.e12, t), flux::mix(from.d0, to.d0, t),   flux::mix(from.dx, to.dx, t),
            flux::mix(from.dy, to.dy, t),   flux::mix(from.dz, to.dz, t),
        }
            .normalize();
    }

    // half-angle and axis
    f32 half_angle = flux::acos(cos_half);
    f32 sin_half = flux::sin(half_angle);
    f32 inv_sin = 1.0f / sin_half;

    // screw axis (normalized bivector part)
    f32 ax = n.e23 * inv_sin;
    f32 ay = n.e31 * inv_sin;
    f32 az = n.e12 * inv_sin;

    // dual part encodes pitch (translation along screw axis)
    f32 pitch = -2.0f * n.d0 * inv_sin;

    // scale by t
    f32 ta = half_angle * t;
    f32 tp = pitch * t;

    f32 cos_ta = flux::cos(ta);
    f32 sin_ta = flux::sin(ta);

    motor3 scaled = {
        .s = cos_ta,
        .e23 = sin_ta * ax,
        .e31 = sin_ta * ay,
        .e12 = sin_ta * az,
        .d0 = -0.5f * tp * sin_ta,
        .dx = 0.5f * tp * cos_ta * ax,
        .dy = 0.5f * tp * cos_ta * ay,
        .dz = 0.5f * tp * cos_ta * az,
    };

    return scaled * from;
}

motor3 motor3::operator*(const motor3 &o) const {
    // rotor * rotor
    f32 rs = s * o.s - e23 * o.e23 - e31 * o.e31 - e12 * o.e12;
    f32 rx = s * o.e23 + e23 * o.s + e31 * o.e12 - e12 * o.e31;
    f32 ry = s * o.e31 + e31 * o.s + e12 * o.e23 - e23 * o.e12;
    f32 rz = s * o.e12 + e12 * o.s + e23 * o.e31 - e31 * o.e23;

    // dual part: a.rotor * b.dual + a.dual * b.rotor
    f32 dd0 = s * o.d0 + d0 * o.s - e23 * o.dx - dx * o.e23 - e31 * o.dy - dy * o.e31 - e12 * o.dz - dz * o.e12;
    f32 ddx = s * o.dx + dx * o.s + e23 * o.d0 + d0 * o.e23 + e31 * o.dz + dz * o.e12 - e12 * o.dy - dy * o.e31;
    f32 ddy = s * o.dy + dy * o.s + e31 * o.d0 + d0 * o.e31 + e12 * o.dx + dx * o.e23 - e23 * o.dz - dz * o.e12;
    f32 ddz = s * o.dz + dz * o.s + e12 * o.d0 + d0 * o.e12 + e23 * o.dy + dy * o.e31 - e31 * o.dx - dx * o.e23;

    return {rs, rx, ry, rz, dd0, ddx, ddy, ddz};
}

void motor3::operator*=(const motor3 &o) {
    *this = *this * o;
}

motor3 motor3::normalize() const {
    // normalize rotor part
    f32 rotor_len = flux::approximate_sqrt(s * s + e23 * e23 + e31 * e31 + e12 * e12);
    if (rotor_len < EPSILON) {
        return motor3::identity();
    }

    f32 inv = 1.0f / rotor_len;
    f32 ns = s * inv;
    f32 ne23 = e23 * inv;
    f32 ne31 = e31 * inv;
    f32 ne12 = e12 * inv;

    // project out any component of dual part parallel to rotor part
    // ensures the motor constraint: <rotor, dual> = 0
    f32 dot = ns * d0 + ne23 * dx + ne31 * dy + ne12 * dz;
    f32 nd0 = (d0 - dot * ns) * inv;
    f32 ndx = (dx - dot * ne23) * inv;
    f32 ndy = (dy - dot * ne31) * inv;
    f32 ndz = (dz - dot * ne12) * inv;

    return {ns, ne23, ne31, ne12, nd0, ndx, ndy, ndz};
}

motor3 motor3::reverse() const {
    // reverse negates grade-2 elements (bivectors)
    return {s, -e23, -e31, -e12, d0, -dx, -dy, -dz};
}

vec3 motor3::apply_point(const vec3 &p) const {
    // sandwich product: M p M̃
    // extract rotation and translation directly for efficiency
    rotor3 r = {s, e23, e31, e12};
    vec3 rotated = r.apply(p);

    // translation = 2 * dual * reverse(rotor)
    // t = -2(d0*rotor + dual x rotor) simplified:
    f32 tx = 2.0f * (-d0 * e23 + dx * s - dy * e12 + dz * e31);
    f32 ty = 2.0f * (-d0 * e31 + dy * s - dz * e23 + dx * e12);
    f32 tz = 2.0f * (-d0 * e12 + dz * s - dx * e31 + dy * e23);

    return {rotated.x - tx, rotated.y - ty, rotated.z - tz};
}

vec3 motor3::apply_direction(const vec3 &d) const {
    // directions are translation-invariant, just rotate
    rotor3 r = {s, e23, e31, e12};
    return r.apply(d);
}

rotor3 motor3::get_rotation() const {
    return rotor3{s, e23, e31, e12}.normalize();
}

vec3 motor3::get_translation() const {
    // t = -2 * dual * reverse(rotor)
    f32 tx = 2.0f * (-d0 * e23 + dx * s - dy * e12 + dz * e31);
    f32 ty = 2.0f * (-d0 * e31 + dy * s - dz * e23 + dx * e12);
    f32 tz = 2.0f * (-d0 * e12 + dz * s - dx * e31 + dy * e23);
    return {-tx, -ty, -tz};
}

mat4 motor3::to_matrix() const {
    mat4 result = mat4::identity();

    rotor3 r = {s, e23, e31, e12};

    f32 xx = e23 * e23;
    f32 xy = e23 * e31;
    f32 xz = e23 * e12;
    f32 xs = e23 * s;
    f32 yy = e31 * e31;
    f32 yz = e31 * e12;
    f32 ys = e31 * s;
    f32 zz = e12 * e12;
    f32 zs = e12 * s;

    result.m00 = 1.0f - 2.0f * (yy + zz);
    result.m01 = 2.0f * (xy + zs);
    result.m02 = 2.0f * (xz - ys);

    result.m10 = 2.0f * (xy - zs);
    result.m11 = 1.0f - 2.0f * (xx + zz);
    result.m12 = 2.0f * (yz + xs);

    result.m20 = 2.0f * (xz + ys);
    result.m21 = 2.0f * (yz - xs);
    result.m22 = 1.0f - 2.0f * (xx + yy);

    vec3 t = get_translation();
    result.m30 = t.x;
    result.m31 = t.y;
    result.m32 = t.z;

    return result;
}
