#include "simd.hpp"

#ifdef PLATFORM_ARCH_X86_64

// Vector operations
void f32x4_add(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movups (%1), %%xmm1\n\t"
                 "addps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_sub(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movups (%1), %%xmm1\n\t"
                 "subps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_mul(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movups (%1), %%xmm1\n\t"
                 "mulps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_div(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movups (%1), %%xmm1\n\t"
                 "divps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_add_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movss %1, %%xmm1\n\t"
                 "shufps $0x00, %%xmm1, %%xmm1\n\t"
                 "addps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "m"(scalar), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_sub_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movss %1, %%xmm1\n\t"
                 "shufps $0x00, %%xmm1, %%xmm1\n\t"
                 "subps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "m"(scalar), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_mul_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movss %1, %%xmm1\n\t"
                 "shufps $0x00, %%xmm1, %%xmm1\n\t"
                 "mulps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "m"(scalar), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_div_scalar(const f32 *a, f32 scalar, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movss %1, %%xmm1\n\t"
                 "shufps $0x00, %%xmm1, %%xmm1\n\t"
                 "divps %%xmm1, %%xmm0\n\t"
                 "movups %%xmm0, (%2)"
                 :
                 : "r"(a), "m"(scalar), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

void f32x4_dot(const f32 *a, const f32 *b, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movups (%1), %%xmm1\n\t"
                 "mulps %%xmm1, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "movss %%xmm0, (%2)"
                 :
                 : "r"(a), "r"(b), "r"(result)
                 : "xmm0", "xmm1", "memory");
}

f32 f32x4_length_squared(const f32 *a) {
    f32 result;
    asm volatile("movups (%1), %%xmm0\n\t"
                 "mulps %%xmm0, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "movss %%xmm0, %0"
                 : "=m"(result)
                 : "r"(a)
                 : "xmm0");
    return result;
}

f32 f32x4_length(const f32 *a) {
    f32 result;
    asm volatile("movups (%1), %%xmm0\n\t"
                 "mulps %%xmm0, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "haddps %%xmm0, %%xmm0\n\t"
                 "sqrtss %%xmm0, %%xmm0\n\t"
                 "movss %%xmm0, %0"
                 : "=m"(result)
                 : "r"(a)
                 : "xmm0");
    return result;
}

void f32x4_normalize(const f32 *a, f32 *result) {
    asm volatile("movups (%0), %%xmm0\n\t"
                 "movaps %%xmm0, %%xmm1\n\t"
                 "mulps %%xmm1, %%xmm1\n\t"
                 "haddps %%xmm1, %%xmm1\n\t"
                 "haddps %%xmm1, %%xmm1\n\t"
                 "sqrtss %%xmm1, %%xmm1\n\t"

                 "xorps %%xmm2, %%xmm2\n\t"
                 "comiss %%xmm2, %%xmm1\n\t"
                 "je 1f\n\t"

                 "shufps $0x00, %%xmm1, %%xmm1\n\t"
                 "divps %%xmm1, %%xmm0\n\t"

                 "1:\n\t"
                 "movups %%xmm0, (%1)"
                 :
                 : "r"(a), "r"(result)
                 : "xmm0", "xmm1", "xmm2", "memory");
}

void f32x16_mul(const f32 *a, const f32 *b, f32 *result) {
    asm volatile(
        // Load matrix A columns into xmm4-xmm7
        "movups (%0), %%xmm4\n\t"
        "movups 16(%0), %%xmm5\n\t"
        "movups 32(%0), %%xmm6\n\t"
        "movups 48(%0), %%xmm7\n\t"

        // Initialize offset counter
        "xor %%rax, %%rax\n\t"
        "mov $4, %%rcx\n\t"

        "2:\n\t"
        // Load B column
        "movups (%1,%%rax), %%xmm0\n\t"

        // Broadcast B[0] and multiply
        "movaps %%xmm0, %%xmm1\n\t"
        "shufps $0x00, %%xmm1, %%xmm1\n\t"
        "mulps %%xmm4, %%xmm1\n\t"

        // Broadcast B[1] and multiply-add
        "movaps %%xmm0, %%xmm2\n\t"
        "shufps $0x55, %%xmm2, %%xmm2\n\t"
        "mulps %%xmm5, %%xmm2\n\t"
        "addps %%xmm2, %%xmm1\n\t"

        // Broadcast B[2] and multiply-add
        "movaps %%xmm0, %%xmm2\n\t"
        "shufps $0xAA, %%xmm2, %%xmm2\n\t"
        "mulps %%xmm6, %%xmm2\n\t"
        "addps %%xmm2, %%xmm1\n\t"

        // Broadcast B[3] and multiply-add
        "movaps %%xmm0, %%xmm2\n\t"
        "shufps $0xFF, %%xmm2, %%xmm2\n\t"
        "mulps %%xmm7, %%xmm2\n\t"
        "addps %%xmm2, %%xmm1\n\t"

        // Store result column
        "movups %%xmm1, (%2,%%rax)\n\t"

        "add $16, %%rax\n\t"
        "dec %%rcx\n\t"
        "jnz 2b"
        :
        : "r"(a), "r"(b), "r"(result)
        : "rax", "rcx", "xmm0", "xmm1", "xmm2", "xmm4", "xmm5", "xmm6", "xmm7", "memory");
}

void f32x16_transpose(const f32 *a, f32 *result) {
    asm volatile(
        // Load matrix
        "movups (%0), %%xmm0\n\t"
        "movups 16(%0), %%xmm1\n\t"
        "movups 32(%0), %%xmm2\n\t"
        "movups 48(%0), %%xmm3\n\t"

        // First interleave
        "movaps %%xmm0, %%xmm4\n\t"
        "unpcklps %%xmm1, %%xmm4\n\t"
        "movaps %%xmm0, %%xmm5\n\t"
        "unpckhps %%xmm1, %%xmm5\n\t"

        "movaps %%xmm2, %%xmm6\n\t"
        "unpcklps %%xmm3, %%xmm6\n\t"
        "movaps %%xmm2, %%xmm7\n\t"
        "unpckhps %%xmm3, %%xmm7\n\t"

        // Second interleave
        "movaps %%xmm4, %%xmm0\n\t"
        "unpcklps %%xmm6, %%xmm0\n\t"
        "movaps %%xmm4, %%xmm1\n\t"
        "unpckhps %%xmm6, %%xmm1\n\t"

        "movaps %%xmm5, %%xmm2\n\t"
        "unpcklps %%xmm7, %%xmm2\n\t"
        "movaps %%xmm5, %%xmm3\n\t"
        "unpckhps %%xmm7, %%xmm3\n\t"

        // Store transposed matrix
        "movups %%xmm0, (%1)\n\t"
        "movups %%xmm1, 16(%1)\n\t"
        "movups %%xmm2, 32(%1)\n\t"
        "movups %%xmm3, 48(%1)"
        :
        : "r"(a), "r"(result)
        : "xmm0", "xmm1", "xmm2", "xmm3", "xmm4", "xmm5", "xmm6", "xmm7", "memory");
}

void f32x16_transform_f32x4(const f32 *mat, const f32 *vec, f32 *result) {
    asm volatile(
        // Load vector
        "movups (%1), %%xmm0\n\t"

        // Load matrix columns
        "movups (%0), %%xmm1\n\t"
        "movups 16(%0), %%xmm2\n\t"
        "movups 32(%0), %%xmm3\n\t"
        "movups 48(%0), %%xmm4\n\t"

        // Broadcast x and multiply
        "movaps %%xmm0, %%xmm5\n\t"
        "shufps $0x00, %%xmm5, %%xmm5\n\t"
        "mulps %%xmm1, %%xmm5\n\t"

        // Broadcast y and multiply-add
        "movaps %%xmm0, %%xmm6\n\t"
        "shufps $0x55, %%xmm6, %%xmm6\n\t"
        "mulps %%xmm2, %%xmm6\n\t"
        "addps %%xmm6, %%xmm5\n\t"

        // Broadcast z and multiply-add
        "movaps %%xmm0, %%xmm6\n\t"
        "shufps $0xAA, %%xmm6, %%xmm6\n\t"
        "mulps %%xmm3, %%xmm6\n\t"
        "addps %%xmm6, %%xmm5\n\t"

        // Broadcast w and multiply-add
        "movaps %%xmm0, %%xmm6\n\t"
        "shufps $0xFF, %%xmm6, %%xmm6\n\t"
        "mulps %%xmm4, %%xmm6\n\t"
        "addps %%xmm6, %%xmm5\n\t"

        // Store result
        "movups %%xmm5, (%2)"
        :
        : "r"(mat), "r"(vec), "r"(result)
        : "xmm0", "xmm1", "xmm2", "xmm3", "xmm4", "xmm5", "xmm6", "memory");
}

#endif
