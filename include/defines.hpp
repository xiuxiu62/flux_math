#pragma once

#ifdef DEBUG
#define when_debug(...) __VA_ARGS__
#define when_debug_else(debug_code, release_code) debug_code
#define debug_enabled true
#else
#define when_debug(...)
#define when_debug_else(debug_code, release_code) release_code
#define debug_enabled false
#endif

#ifdef FLUX_STATIC
#define FLUX_EXPORT extern "C"
#define when_static(...) __VA_ARGS__
#define when_shared(...)
#else
#define FLUX_SHARED
#ifdef PLATFORM_WIN
#define FLUX_EXPORT extern "C" __declspec(dllexport)
#else
#define FLUX_EXPORT extern "C" __attribute__((visibility("default")))
#endif
#define when_static(...)
#define when_shared(...) __VA_ARGS__
#endif

#define kb(SIZE) (1024 * (SIZE))
#define mb(SIZE) (1024 * 1024 * (SIZE))
#define gb(SIZE) (1024 * 1024 * 1024 * (SIZE))

// TODO(xiu): set isize and usize from build defintions
using i8 = signed char;
using i16 = short;
using i32 = int;
using i64 = long long;
using isize = i64;

using u8 = unsigned char;
using u16 = unsigned short;
using u32 = unsigned int;
using u64 = unsigned long long;
using usize = u64;

using f32 = float;
using f64 = double;

#define i8_max 127
#define i8_min (-128)
#define i16_max 32767
#define i16_min (-32768)
#define i32_max 2147483647
#define i32_min (-2147483648)
#define i64_max 9223372036854775807LL
#define i64_min (-9223372036854775808LL)
#define isize_max 9223372036854775807LL
#define isize_min (-9223372036854775808LL)

#define u8_max 0xFF
#define u16_max 0xFFFF
#define u32_max 0xFFFFFFFF
#define u64_max 0xffffffffffffffff
#define usize_max 0xFFFFFFFFFFFFFFFF

#define f32_max 3.40282347e+38f
#define f32_min (-3.40282347e+38f)
#define f32_epsilon 1.19209290e-07f

#define f64_max 1.7976931348623157e+308
#define f64_min (-1.7976931348623157e+308)
#define f64_epsilon 2.2204460492503131e-16

struct version {
    u16 major = 0;
    u16 minor = 0;
    u16 patch = 0;
    u16 _padding = 0;

    constexpr version() : major(0), minor(0), patch(0), _padding(0) {
    }

    constexpr version(u16 major, u16 minor, u16 patch) : major(major), minor(minor), patch(patch), _padding(0) {
    }

    constexpr bool operator==(version other) const {
        return major == other.major && minor == other.minor && patch == other.patch;
    }

    constexpr bool operator!=(version other) const {
        return major != other.major || minor != other.minor || patch != other.patch;
    }

    constexpr bool is_compatible_with(version required) const {
        return major == required.major &&
               (minor > required.minor || (minor == required.minor && patch > required.patch));
    }
};

#define static_array(type, ident, ...)                                                                                 \
    static constexpr auto ident = [] {                                                                                 \
        constexpr type _arr[] = {__VA_ARGS__};                                                                         \
        struct {                                                                                                       \
            type data[sizeof(_arr) / sizeof(type)];                                                                    \
            u32 count;                                                                                                 \
        } result;                                                                                                      \
        for (u32 i = 0; i < sizeof(_arr) / sizeof(type); ++i)                                                          \
            result.data[i] = _arr[i];                                                                                  \
        result.count = sizeof(_arr) / sizeof(type);                                                                    \
        return result;                                                                                                 \
    }()
