#include "simd.hpp"

#ifdef PLATFORM_ARCH_AARCH64

// Vector operations
void f32x4_add(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "ld1 {v1.4s}, [%1]\n\t"
                 "fadd v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_sub(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "ld1 {v1.4s}, [%1]\n\t"
                 "fsub v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_mul(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "ld1 {v1.4s}, [%1]\n\t"
                 "fmul v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_div(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "ld1 {v1.4s}, [%1]\n\t"
                 "fdiv v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_add_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "dup v1.4s, %w1\n\t"
                 "fadd v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "w"(scalar), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_sub_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "dup v1.4s, %w1\n\t"
                 "fsub v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "w"(scalar), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_mul_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "dup v1.4s, %w1\n\t"
                 "fmul v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "w"(scalar), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_div_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "dup v1.4s, %w1\n\t"
                 "fdiv v0.4s, v0.4s, v1.4s\n\t"
                 "st1 {v0.4s}, [%2]"
                 :
                 : "r"(a), "w"(scalar), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x4_dot(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "ld1 {v1.4s}, [%1]\n\t"
                 "fmul v0.4s, v0.4s, v1.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "str s0, [%2]"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "v0", "v1", "memory");
}

f32 f32x4_length_squared(const f32 *a) {
    f32 result;
    asm volatile("ld1 {v0.4s}, [%1]\n\t"
                 "fmul v0.4s, v0.4s, v0.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "str s0, [%0]"
                 : "=Q"(result)
                 : "r"(a)
                 : "v0");
    return result;
}

f32 f32x4_length(const f32 *a) {
    f32 result;
    asm volatile("ld1 {v0.4s}, [%1]\n\t"
                 "fmul v0.4s, v0.4s, v0.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "faddp v0.4s, v0.4s, v0.4s\n\t"
                 "fsqrt s0, s0\n\t"
                 "str s0, [%0]"
                 : "=Q"(result)
                 : "r"(a)
                 : "v0");
    return result;
}

void f32x4_normalize(const f32 *a, f32 *result) {
    asm volatile("ld1 {v0.4s}, [%0]\n\t"
                 "fmul v1.4s, v0.4s, v0.4s\n\t"
                 "faddp v1.4s, v1.4s, v1.4s\n\t"
                 "faddp v1.4s, v1.4s, v1.4s\n\t"
                 "fsqrt s1, s1\n\t"

                 "fcmp s1, #0.0\n\t"
                 "b.eq 1f\n\t"

                 "dup v1.4s, v1.s[0]\n\t"
                 "fdiv v0.4s, v0.4s, v1.4s\n\t"

                 "1:\n\t"
                 "st1 {v0.4s}, [%1]"
                 :
                 : "r"(a), "r"(result)
                 : "v0", "v1", "memory");
}

void f32x16_mul(const f32 *a, const f32 *b, f32 *result) {
    asm volatile(
        // Load matrix A columns into v4-v7
        "ld1 {v4.4s}, [%0]\n\t"
        "ld1 {v5.4s}, [%0, #16]\n\t"
        "ld1 {v6.4s}, [%0, #32]\n\t"
        "ld1 {v7.4s}, [%0, #48]\n\t"

        // Initialize offset counter
        "mov x3, #0\n\t"
        "mov x4, #4\n\t"

        "2:\n\t"
        // Load B column
        "ld1 {v0.4s}, [%1, x3]\n\t"

        // Multiply A columns by broadcast B elements
        "fmul v1.4s, v4.4s, v0.s[0]\n\t"
        "fmla v1.4s, v5.4s, v0.s[1]\n\t"
        "fmla v1.4s, v6.4s, v0.s[2]\n\t"
        "fmla v1.4s, v7.4s, v0.s[3]\n\t"

        // Store result column
        "st1 {v1.4s}, [%2, x3]\n\t"

        "add x3, x3, #16\n\t"
        "subs x4, x4, #1\n\t"
        "b.ne 2b"
        :
        : "r"(a), "r"(b), "r"(result)
        : "x3", "x4", "v0", "v1", "v4", "v5", "v6", "v7", "memory");
}

void f32x16_transpose(const f32 *a, f32 *result) {
    asm volatile(
        // Load matrix
        "ld1 {v0.4s}, [%0]\n\t"
        "ld1 {v1.4s}, [%0, #16]\n\t"
        "ld1 {v2.4s}, [%0, #32]\n\t"
        "ld1 {v3.4s}, [%0, #48]\n\t"

        // Transpose using zip/unzip operations
        // First level: interleave elements within pairs
        "zip1 v4.4s, v0.4s, v1.4s\n\t" // [a0,b0,a1,b1]
        "zip2 v5.4s, v0.4s, v1.4s\n\t" // [a2,b2,a3,b3]
        "zip1 v6.4s, v2.4s, v3.4s\n\t" // [c0,d0,c1,d1]
        "zip2 v7.4s, v2.4s, v3.4s\n\t" // [c2,d2,c3,d3]

        // Second level: interleave pairs
        "zip1 v0.2d, v4.2d, v6.2d\n\t" // [a0,b0,c0,d0]
        "zip2 v1.2d, v4.2d, v6.2d\n\t" // [a1,b1,c1,d1]
        "zip1 v2.2d, v5.2d, v7.2d\n\t" // [a2,b2,c2,d2]
        "zip2 v3.2d, v5.2d, v7.2d\n\t" // [a3,b3,c3,d3]

        // Store transposed matrix
        "st1 {v0.4s}, [%1]\n\t"
        "st1 {v1.4s}, [%1, #16]\n\t"
        "st1 {v2.4s}, [%1, #32]\n\t"
        "st1 {v3.4s}, [%1, #48]"
        :
        : "r"(a), "r"(result)
        : "v0", "v1", "v2", "v3", "v4", "v5", "v6", "v7", "memory");
}

void f32x16_transform_f32x4(const f32 *mat, const f32 *vec, f32 *result) {
    asm volatile(
        // Load vector
        "ld1 {v0.4s}, [%1]\n\t"

        // Load matrix columns
        "ld1 {v1.4s}, [%0]\n\t"
        "ld1 {v2.4s}, [%0, #16]\n\t"
        "ld1 {v3.4s}, [%0, #32]\n\t"
        "ld1 {v4.4s}, [%0, #48]\n\t"

        // Multiply-accumulate using fused operations
        "fmul v5.4s, v1.4s, v0.s[0]\n\t"
        "fmla v5.4s, v2.4s, v0.s[1]\n\t"
        "fmla v5.4s, v3.4s, v0.s[2]\n\t"
        "fmla v5.4s, v4.4s, v0.s[3]\n\t"

        // Store result
        "st1 {v5.4s}, [%2]"
        :
        : "r"(mat), "r"(vec), "r"(result)
        : "v0", "v1", "v2", "v3", "v4", "v5", "memory");
}

#endif
