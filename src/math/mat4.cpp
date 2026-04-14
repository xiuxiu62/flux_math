#include "math.hpp"

using namespace flux;

mat4 mat4::translation(const vec3 &translation) {
    return mat4::translation(translation.x, translation.y, translation.z);
}

mat4 mat4::translation(float x, float y, float z) {
    mat4 result = identity();

    result.cols[3][0] = x;
    result.cols[3][1] = y;
    result.cols[3][2] = z;

    return result;
}

mat4 mat4::looking_at(const vec3 &eye, const vec3 &center, const vec3 &up) {
    vec3 f = {center.x - eye.x, center.y - eye.y, center.z - eye.z};

    // Normalize f
    f32 f_len = flux::approximate_sqrt(f.x * f.x + f.y * f.y + f.z * f.z);
    if (f_len > 1e-6f) {
        f.x /= f_len;
        f.y /= f_len;
        f.z /= f_len;
    }

    // Calculate right vector
    vec3 r = {up.y * f.z - up.z * f.y, up.z * f.x - up.x * f.z, up.x * f.y - up.y * f.x};

    // Normalize r
    f32 r_len = flux::approximate_sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
    if (r_len > 1e-6f) {
        r.x /= r_len;
        r.y /= r_len;
        r.z /= r_len;
    }

    // Calculate up vector
    vec3 u = {f.y * r.z - f.z * r.y, f.z * r.x - f.x * r.z, f.x * r.y - f.y * r.x};

    mat4 result = mat4::identity();

    result.m00 = r.x;
    result.m10 = r.y;
    result.m20 = r.z;

    result.m01 = u.x;
    result.m11 = u.y;
    result.m21 = u.z;

    result.m02 = -f.x;
    result.m12 = -f.y;
    result.m22 = -f.z;

    result.m30 = -(r.x * eye.x + r.y * eye.y + r.z * eye.z);
    result.m31 = -(u.x * eye.x + u.y * eye.y + u.z * eye.z);
    result.m32 = (f.x * eye.x + f.y * eye.y + f.z * eye.z);

    return result;
}

mat4 mat4::operator*(const mat4 &m) const {
    return {.simd = this->simd.mul(m.simd)};
}

void mat4::operator*=(const mat4 &m) {
    *this = *this * m;
}

// Scalar multiplication
mat4 mat4::operator*(f32 scalar) const {
    mat4 result;

    // Multiply each column by the scalar using SIMD
    for (int i = 0; i < 4; i++) {
        f32x4 col = f32x4(cols[i][0], cols[i][1], cols[i][2], cols[i][3]);
        f32x4 scaled = col.mul_scalar(scalar);
        result.cols[i][0] = scaled.data[0];
        result.cols[i][1] = scaled.data[1];
        result.cols[i][2] = scaled.data[2];
        result.cols[i][3] = scaled.data[3];
    }

    return result;
}

// Scalar multiplication and assignment
void mat4::operator*=(f32 scalar) {
    *this = *this * scalar;
}

// Get a specific column as Vec4
vec4 mat4::column(int index) const {
    return {cols[index][0], cols[index][1], cols[index][2], cols[index][3]};
}

// Get a specific row as Vec4
vec4 mat4::row(int index) const {
    return {cols[0][index], cols[1][index], cols[2][index], cols[3][index]};
}

mat4 mat4::transpose() const {
    return {.simd = this->simd.transpose()};
}

f32 mat4::determinant() const {
    // Calculate cofactors for the first row
    f32 cof00 = m11 * (m22 * m33 - m23 * m32) - m12 * (m21 * m33 - m23 * m31) + m13 * (m21 * m32 - m22 * m31);
    f32 cof01 = -(m10 * (m22 * m33 - m23 * m32) - m12 * (m20 * m33 - m23 * m30) + m13 * (m20 * m32 - m22 * m30));
    f32 cof02 = m10 * (m21 * m33 - m23 * m31) - m11 * (m20 * m33 - m23 * m30) + m13 * (m20 * m31 - m21 * m30);
    f32 cof03 = -(m10 * (m21 * m32 - m22 * m31) - m11 * (m20 * m32 - m22 * m30) + m12 * (m20 * m31 - m21 * m30));

    // Calculate determinant using cofactors of the first row
    return m00 * cof00 + m01 * cof01 + m02 * cof02 + m03 * cof03;
}

mat4 mat4::inverse() const {
    // Calculate the determinant first
    f32 det = determinant();

    // Check if the determinant is 0 (matrix is not invertible)
    if (abs(det) < 1e-6f) {
        // Return identity if not invertible
        return mat4::identity();
    }

    f32 invDet = 1.0f / det;

    // Calculate cofactors and adjugate matrix
    mat4 result;

    // First row
    result.m00 = ((m11 * m22 * m33) + (m12 * m23 * m31) + (m13 * m21 * m32) - (m11 * m23 * m32) - (m12 * m21 * m33) -
                  (m13 * m22 * m31)) *
                 invDet;
    result.m01 = ((m01 * m23 * m32) + (m02 * m21 * m33) + (m03 * m22 * m31) - (m01 * m22 * m33) - (m02 * m23 * m31) -
                  (m03 * m21 * m32)) *
                 invDet;
    result.m02 = ((m01 * m12 * m33) + (m02 * m13 * m31) + (m03 * m11 * m32) - (m01 * m13 * m32) - (m02 * m11 * m33) -
                  (m03 * m12 * m31)) *
                 invDet;
    result.m03 = ((m01 * m13 * m22) + (m02 * m11 * m23) + (m03 * m12 * m21) - (m01 * m12 * m23) - (m02 * m13 * m21) -
                  (m03 * m11 * m22)) *
                 invDet;

    // Second row
    result.m10 = ((m10 * m23 * m32) + (m12 * m20 * m33) + (m13 * m22 * m30) - (m10 * m22 * m33) - (m12 * m23 * m30) -
                  (m13 * m20 * m32)) *
                 invDet;
    result.m11 = ((m00 * m22 * m33) + (m02 * m23 * m30) + (m03 * m20 * m32) - (m00 * m23 * m32) - (m02 * m20 * m33) -
                  (m03 * m22 * m30)) *
                 invDet;
    result.m12 = ((m00 * m13 * m32) + (m02 * m10 * m33) + (m03 * m12 * m30) - (m00 * m12 * m33) - (m02 * m13 * m30) -
                  (m03 * m10 * m32)) *
                 invDet;
    result.m13 = ((m00 * m12 * m23) + (m02 * m13 * m20) + (m03 * m10 * m22) - (m00 * m13 * m22) - (m02 * m10 * m23) -
                  (m03 * m12 * m20)) *
                 invDet;

    // Third row
    result.m20 = ((m10 * m21 * m33) + (m11 * m23 * m30) + (m13 * m20 * m31) - (m10 * m23 * m31) - (m11 * m20 * m33) -
                  (m13 * m21 * m30)) *
                 invDet;
    result.m21 = ((m00 * m23 * m31) + (m01 * m20 * m33) + (m03 * m21 * m30) - (m00 * m21 * m33) - (m01 * m23 * m30) -
                  (m03 * m20 * m31)) *
                 invDet;
    result.m22 = ((m00 * m11 * m33) + (m01 * m13 * m30) + (m03 * m10 * m31) - (m00 * m13 * m31) - (m01 * m10 * m33) -
                  (m03 * m11 * m30)) *
                 invDet;
    result.m23 = ((m00 * m13 * m21) + (m01 * m10 * m23) + (m03 * m11 * m20) - (m00 * m11 * m23) - (m01 * m13 * m20) -
                  (m03 * m10 * m21)) *
                 invDet;

    // Fourth row
    result.m30 = ((m10 * m22 * m31) + (m11 * m20 * m32) + (m12 * m21 * m30) - (m10 * m21 * m32) - (m11 * m22 * m30) -
                  (m12 * m20 * m31)) *
                 invDet;
    result.m31 = ((m00 * m21 * m32) + (m01 * m22 * m30) + (m02 * m20 * m31) - (m00 * m22 * m31) - (m01 * m20 * m32) -
                  (m02 * m21 * m30)) *
                 invDet;
    result.m32 = ((m00 * m12 * m31) + (m01 * m10 * m32) + (m02 * m11 * m30) - (m00 * m11 * m32) - (m01 * m12 * m30) -
                  (m02 * m10 * m31)) *
                 invDet;
    result.m33 = ((m00 * m11 * m22) + (m01 * m12 * m20) + (m02 * m10 * m21) - (m00 * m12 * m21) - (m01 * m10 * m22) -
                  (m02 * m11 * m20)) *
                 invDet;

    return result;
}

mat4 mat4::translate(const vec3 &translation) {
    return {
        // clang-format off
            1.0f, 0.0f, 0.0f, 0.0f,
            0.0f, 1.0f, 0.0f, 0.0f,
            0.0f, 0.0f, 1.0f, 0.0f,
            translation.x, translation.y, translation.z, 1.0f,
        // clang-format on
    };
}

mat4 mat4::scale(const vec3 &scale) {
    return {
        // clang-format off
            scale.x, 0.0f, 0.0f, 0.0f,
            0.0f, scale.y, 0.0f, 0.0f,
            0.0f, 0.0f, scale.z, 0.0f,
            0.0f, 0.0f, 0.0f, 1.0f,
        // clang-format on
    };
}

mat4 mat4::scale(f32 scalar) {
    return scale(vec3::splat(scalar));
}

mat4 mat4::rotate(const rotor3 &r) {
    mat4 result = mat4::identity();

    rotor3 rn = r.normalize();

    f32 s = rn.scalar;
    f32 bx = rn.e23;
    f32 by = rn.e31;
    f32 bz = rn.e12;

    f32 xx = bx * bx;
    f32 xy = bx * by;
    f32 xz = bx * bz;
    f32 xs = bx * s;

    f32 yy = by * by;
    f32 yz = by * bz;
    f32 ys = by * s;

    f32 zz = bz * bz;
    f32 zs = bz * s;

    // First column
    result.m00 = 1.0f - 2.0f * (yy + zz);
    result.m01 = 2.0f * (xy + zs);
    result.m02 = 2.0f * (xz - ys);

    // Second column
    result.m10 = 2.0f * (xy - zs);
    result.m11 = 1.0f - 2.0f * (xx + zz);
    result.m12 = 2.0f * (yz + xs);

    // Third column
    result.m20 = 2.0f * (xz + ys);
    result.m21 = 2.0f * (yz - xs);
    result.m22 = 1.0f - 2.0f * (xx + yy);

    return result;
}

mat4 mat4::rotate_matrix_x(f32 angle) {
    vec3 axis = vec3::x_axis();
    rotor3 rotor = rotor3::from_axis_angle(axis, angle);

    return rotate(rotor);
}

mat4 mat4::rotate_matrix_y(f32 angle) {
    vec3 axis = vec3::y_axis();
    rotor3 rotor = rotor3::from_axis_angle(axis, angle);

    return rotate(rotor);
}

// Create a rotation matrix around the Z axis using Rot3
mat4 mat4::rotate_matrix_z(f32 angle) {
    vec3 axis = vec3::z_axis();
    rotor3 rotor = rotor3::from_axis_angle(axis, angle);

    return rotate(rotor);
}

// Create a rotation matrix around an arbitrary axis using Rot3
mat4 mat4::rotate(f32 angle, const vec3 &axis) {
    rotor3 rotor = rotor3::from_axis_angle(axis, angle);
    return rotate(rotor);
}

mat4 mat4::orthographic_projection(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z) {
    mat4 result = mat4::zero();

    f32 width = right - left;
    f32 height = top - bottom;
    f32 depth = far_z - near_z;

    result.m00 = 2.0f / width;
    result.m11 = 2.0f / height;
    result.m22 = -2.0f / depth;
    result.m30 = -(right + left) / width;
    result.m31 = -(top + bottom) / height;
    result.m32 = -(far_z + near_z) / depth;
    result.m33 = 1.0f;

    return result;
}

mat4 mat4::perspective(f32 fov_y, f32 aspect, f32 near_z, f32 far_z) {
    mat4 result = mat4::zero();

    f32 f = 1.0f / tan(fov_y * 0.5f);

    result.m00 = f / aspect;
    result.m11 = -f;
    result.m22 = far_z / (near_z - far_z);
    result.m23 = -1.0f;
    result.m32 = (near_z * far_z) / (near_z - far_z);

    return result;
}

mat4 mat4::orthographic(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z) {
    mat4 result = mat4::zero();

    f32 rl = right - left;
    f32 tb = top - bottom;
    f32 fn = far_z - near_z;

    result.m00 = 2.0f / rl;
    result.m11 = 2.0f / tb;
    result.m22 = -1.0f / fn;
    result.m30 = -(right + left) / rl;
    result.m31 = -(top + bottom) / tb;
    result.m32 = -near_z / fn;
    result.m33 = 1.0f;

    return result;
}

// mat4 mat4::orthographic(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z) {
//     mat4 result = mat4::zero();

//     f32 rl = right - left;
//     f32 tb = top - bottom;
//     f32 fn = far_z - near_z;

//     result.m00 = 2.0f / rl;
//     result.m11 = -2.0f / tb;
//     result.m22 = -1.0f / fn;
//     result.m30 = -(right + left) / rl;
//     result.m31 = -(top + bottom) / tb;
//     result.m32 = -near_z / fn;
//     result.m33 = 1.0f;

//     return result;
// }

mat4 mat4::perspective_gl(f32 fov_y, f32 aspect, f32 near_z, f32 far_z) {
    mat4 result = mat4::zero();

    f32 f = 1.0f / tan(fov_y * 0.5f);
    f32 nf = 1.0f / (near_z - far_z);

    result.m00 = f / aspect;
    result.m11 = f;
    result.m22 = (far_z + near_z) * nf;
    result.m23 = -1.0f;
    result.m32 = 2.0f * far_z * near_z * nf;

    return result;
}

mat4 mat4::orthographic_gl(f32 left, f32 right, f32 bottom, f32 top, f32 near_z, f32 far_z) {
    mat4 result = mat4::identity();

    f32 rl = right - left;
    f32 tb = top - bottom;
    f32 fn = far_z - near_z;

    result.m00 = 2.0f / rl;
    result.m11 = 2.0f / tb;
    result.m22 = -2.0f / fn;

    result.m30 = -(right + left) / rl;
    result.m31 = -(top + bottom) / tb;
    result.m32 = -(far_z + near_z) / fn;
    result.m33 = 1.0f;

    return result;
}
mat4 mat4::perspective_projection(f32 fov_y, f32 aspect, f32 near_z, f32 far_z) {
    mat4 result = mat4::zero();

    f32 f = 1.0f / tan(fov_y * 0.5f);
    f32 nf = 1.0f / (near_z - far_z);

    result.m00 = f / aspect;
    result.m11 = f;
    result.m22 = (far_z + near_z) * nf;
    result.m23 = -1.0f;
    result.m32 = 2.0f * far_z * near_z * nf;

    return result;
}

// Transform a Vec4 by a Mat4
vec4 mat4::transform_vec4(const vec4 &vec) const {
    vec4 result;

    // Use your custom f32x16 vector transformation
    f32x4 vec_simd = {vec.x, vec.y, vec.z, vec.w};
    f32x4 result_simd;
    f32x16_transform_f32x4(this->simd.data, vec_simd.data, result_simd.data);

    result.x = result_simd.data[0];
    result.y = result_simd.data[1];
    result.z = result_simd.data[2];
    result.w = result_simd.data[3];

    return result;
}

vec3 mat4::transform_point(const vec3 &point) const {
    vec3 result;

    f32 w = m03 * point.x + m13 * point.y + m23 * point.z + m33;
    f32 inv_w = (abs(w) > 1e-6f) ? 1.0f / w : 1.0f;

    result.x = (m00 * point.x + m10 * point.y + m20 * point.z + m30) * inv_w;
    result.y = (m01 * point.x + m11 * point.y + m21 * point.z + m31) * inv_w;
    result.z = (m02 * point.x + m12 * point.y + m22 * point.z + m32) * inv_w;

    return result;
}

// Transform a vec3 by a mat4 (treating the vec3 as a direction with w=0)
vec3 mat4::transform_direction(const vec3 &dir) const {
    vec3 result;

    result.x = m00 * dir.x + m10 * dir.y + m20 * dir.z;
    result.y = m01 * dir.x + m11 * dir.y + m21 * dir.z;
    result.z = m02 * dir.x + m12 * dir.y + m22 * dir.z;

    return result;
}
