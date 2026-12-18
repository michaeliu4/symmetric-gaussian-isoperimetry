#pragma once
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "The affine guard forbids fast-math and finite-math-only compilation."
#endif
#pragma STDC FENV_ACCESS ON

namespace affine_guard {
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::radix == 2 &&
              std::numeric_limits<double>::digits == 53 &&
              std::numeric_limits<double>::max_exponent == 1024);
constexpr int severe = FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW;

// Volatile operands prevent constant folding of the environment probes.
// Restore the original flags; the probe itself must not contaminate a replay.
inline bool environment() {
    fenv_t saved;
    if (std::fegetenv(&saved)) return false;
    bool ok = std::fegetround() == FE_TONEAREST;
    volatile double one = 1., eps = std::numeric_limits<double>::epsilon();
    volatile double half_eps = eps * .5, three_half_eps = eps * 1.5;
    volatile double tie_even = one + half_eps, tie_odd = one + three_half_eps;
    ok = ok && tie_even == 1. && tie_odd == 1. + 2. * eps;
    volatile double normal = std::numeric_limits<double>::min();
    volatile double denorm = std::numeric_limits<double>::denorm_min();
    volatile double half = .5, two = 2.;
    volatile double tiny = normal * half, restored = tiny * two;
    volatile double tiny_two = denorm + denorm, restored_denorm = tiny_two * half;
    ok = ok && tiny > 0. && restored == normal && tiny_two > denorm &&
         restored_denorm == denorm && denorm > 0.;
    if (std::fesetenv(&saved)) return false;
    return ok;
}

struct startup {
    startup() {
        if (!environment()) {
            std::fprintf(stderr, "AFFINE_GUARD {\"environment_ok\":false}\n");
            std::exit(86);
        }
        if (std::feclearexcept(FE_ALL_EXCEPT)) std::exit(86);
    }
};

inline int finish(int certificate_exit) {
    const int flags = std::fetestexcept(severe);
    const bool ok = environment();
    std::fprintf(stderr,
        "AFFINE_GUARD {\"environment_ok\":%s,\"invalid\":%s,"
        "\"division_by_zero\":%s,\"overflow\":%s,\"certificate_exit\":%d}\n",
        ok ? "true" : "false", flags & FE_INVALID ? "true" : "false",
        flags & FE_DIVBYZERO ? "true" : "false",
        flags & FE_OVERFLOW ? "true" : "false", certificate_exit);
    return (!ok || flags) ? 86 : certificate_exit;
}
} // namespace affine_guard
