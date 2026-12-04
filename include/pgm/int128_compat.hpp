// int128_compat.hpp: an exact signed 128-bit integer for compilers without __int128,
// such as GCC and Clang on 32-bit targets (e.g. 32-bit ARM) and MSVC.
//
// PGM-index's OptimalPiecewiseLinearModel uses __int128 for the slope products of
// 64-bit keys. GCC provides __int128 only on 64-bit targets. On those targets this
// file is not used and PGM is unchanged. Elsewhere, Int128 supplies the operations
// that file needs (+, -, *, /, comparisons, conversion to long double and to
// 64-bit integers) with exact two's-complement arithmetic, so the model it builds
// is the same as on a 64-bit machine.
#pragma once
#include <cstdint>
#include <type_traits>

namespace pgm::internal {

class Int128 {
public:
    std::uint64_t lo = 0;
    std::int64_t hi = 0;

    constexpr Int128() = default;
    template <typename T, std::enable_if_t<std::is_integral_v<T> && std::is_signed_v<T>, int> = 0>
    constexpr Int128(T v) : lo(static_cast<std::uint64_t>(static_cast<std::int64_t>(v))), hi(v < 0 ? -1 : 0) {}
    template <typename T, std::enable_if_t<std::is_integral_v<T> && std::is_unsigned_v<T>, int> = 0>
    constexpr Int128(T v) : lo(static_cast<std::uint64_t>(v)), hi(0) {}

    // from floating point: truncates toward zero, as the built-in conversion does
    template <typename F, std::enable_if_t<std::is_floating_point_v<F>, int> = 0>
    Int128(F v) {
        const bool neg = v < 0;
        long double m = neg ? -static_cast<long double>(v) : static_cast<long double>(v);
        const long double two64 = 18446744073709551616.0L;
        const long double h = m / two64;
        std::uint64_t uh = h >= 1 ? static_cast<std::uint64_t>(h) : 0;
        long double rest = m - static_cast<long double>(uh) * two64;
        if (rest < 0) rest = 0;
        lo = static_cast<std::uint64_t>(rest);
        hi = static_cast<std::int64_t>(uh);
        if (neg) *this = -*this;
    }

    static constexpr Int128 make(std::int64_t h, std::uint64_t l) { Int128 r; r.hi = h; r.lo = l; return r; }

    constexpr bool negative() const { return hi < 0; }

    // implicit, so that a result can initialise PGM's 64-bit intercept; every
    // arithmetic operator below is an exact match and wins over this conversion
    constexpr operator long long() const { return static_cast<long long>(lo); }
    explicit operator long double() const {
        if (negative()) return -static_cast<long double>(-*this);
        return static_cast<long double>(static_cast<std::uint64_t>(hi)) * 18446744073709551616.0L
             + static_cast<long double>(lo);
    }

    constexpr Int128 operator-() const {
        std::uint64_t l = ~lo + 1;
        std::int64_t h = static_cast<std::int64_t>(~static_cast<std::uint64_t>(hi) + (l == 0 ? 1 : 0));
        return make(h, l);
    }
};

constexpr Int128 operator+(const Int128 &a, const Int128 &b) {
    std::uint64_t l = a.lo + b.lo;
    std::uint64_t h = static_cast<std::uint64_t>(a.hi) + static_cast<std::uint64_t>(b.hi) + (l < a.lo ? 1 : 0);
    return Int128::make(static_cast<std::int64_t>(h), l);
}
constexpr Int128 operator-(const Int128 &a, const Int128 &b) { return a + (-b); }

constexpr Int128 operator*(const Int128 &a, const Int128 &b) {
    // product modulo 2^128 (exact whenever the true product fits, as in PGM)
    const std::uint64_t a0 = a.lo & 0xFFFFFFFFu, a1 = a.lo >> 32;
    const std::uint64_t b0 = b.lo & 0xFFFFFFFFu, b1 = b.lo >> 32;
    const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
    const std::uint64_t lo = (p00 & 0xFFFFFFFFu) | (mid << 32);
    std::uint64_t hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    hi += a.lo * static_cast<std::uint64_t>(b.hi) + static_cast<std::uint64_t>(a.hi) * b.lo;
    return Int128::make(static_cast<std::int64_t>(hi), lo);
}

constexpr bool operator==(const Int128 &a, const Int128 &b) { return a.hi == b.hi && a.lo == b.lo; }
constexpr bool operator!=(const Int128 &a, const Int128 &b) { return !(a == b); }
constexpr bool operator<(const Int128 &a, const Int128 &b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
constexpr bool operator>(const Int128 &a, const Int128 &b) { return b < a; }
constexpr bool operator<=(const Int128 &a, const Int128 &b) { return !(b < a); }
constexpr bool operator>=(const Int128 &a, const Int128 &b) { return !(a < b); }

// truncating division, as for the built-in integer types
constexpr Int128 operator/(const Int128 &a, const Int128 &b) {
    const bool neg = a.negative() != b.negative();
    Int128 n = a.negative() ? -a : a;
    Int128 d = b.negative() ? -b : b;
    const std::uint64_t nh = static_cast<std::uint64_t>(n.hi), dh = static_cast<std::uint64_t>(d.hi);
    std::uint64_t qh = 0, ql = 0, rh = 0, rl = 0;
    for (int i = 127; i >= 0; --i) {
        rh = (rh << 1) | (rl >> 63);
        rl <<= 1;
        const std::uint64_t bit = i >= 64 ? (nh >> (i - 64)) & 1u : (n.lo >> i) & 1u;
        rl |= bit;
        if (rh > dh || (rh == dh && rl >= d.lo)) {
            const std::uint64_t borrow = rl < d.lo ? 1 : 0;
            rl -= d.lo;
            rh = rh - dh - borrow;
            if (i >= 64) qh |= 1ull << (i - 64); else ql |= 1ull << i;
        }
    }
    Int128 q = Int128::make(static_cast<std::int64_t>(qh), ql);
    return neg ? -q : q;
}

// mixed integer operands: exact matches, so they are chosen over the conversion
#define PGM_I128_MIXED(op, R)                                                                   \
    template <typename T, std::enable_if_t<std::is_integral_v<T>, int> = 0>                    \
    constexpr R operator op(const Int128 &a, T b) { return a op Int128(b); }                   \
    template <typename T, std::enable_if_t<std::is_integral_v<T>, int> = 0>                    \
    constexpr R operator op(T a, const Int128 &b) { return Int128(a) op b; }
PGM_I128_MIXED(+, Int128)
PGM_I128_MIXED(-, Int128)
PGM_I128_MIXED(*, Int128)
PGM_I128_MIXED(/, Int128)
PGM_I128_MIXED(==, bool)
PGM_I128_MIXED(!=, bool)
PGM_I128_MIXED(<, bool)
PGM_I128_MIXED(>, bool)
PGM_I128_MIXED(<=, bool)
PGM_I128_MIXED(>=, bool)
#undef PGM_I128_MIXED

// floating operands: the integer is converted exactly as long double
#define PGM_I128_FLOAT(op)                                                                      \
    template <typename F, std::enable_if_t<std::is_floating_point_v<F>, int> = 0>              \
    inline long double operator op(const Int128 &a, F b) { return static_cast<long double>(a) op b; } \
    template <typename F, std::enable_if_t<std::is_floating_point_v<F>, int> = 0>              \
    inline long double operator op(F a, const Int128 &b) { return a op static_cast<long double>(b); }
PGM_I128_FLOAT(+)
PGM_I128_FLOAT(-)
PGM_I128_FLOAT(*)
PGM_I128_FLOAT(/)
#undef PGM_I128_FLOAT

}  // namespace pgm::internal
