#pragma once

#include "arithmetic.hpp"

#include <mpfr.h>

#include <array>
#include <utility>

namespace hexproof {

// Independent verifier arithmetic.  The generator has a separate implementation.
// Every endpoint operation names its MPFR rounding direction visibly.
constexpr mpfr_prec_t VERIFY_PRECISION = 256;
constexpr unsigned TICK_BITS = 50;

class Real {
  public:
    Real() { mpfr_init2(value_, VERIFY_PRECISION); }
    Real(const Real& other) {
        mpfr_init2(value_, VERIFY_PRECISION);
        mpfr_set(value_, other.value_, MPFR_RNDN);
    }
    Real& operator=(const Real& other) {
        if (this != &other)
            mpfr_set(value_, other.value_, MPFR_RNDN);
        return *this;
    }
    ~Real() { mpfr_clear(value_); }

    mpfr_ptr get() { return value_; }
    mpfr_srcptr get() const { return value_; }

  private:
    mpfr_t value_;
};

struct Interval {
    Real lo, hi;
};

inline void set_q(Real& out, const Q& q, mpfr_rnd_t rounding) {
    mpfr_set_q(out.get(), q.get_mpq_t(), rounding);
}

inline void set_z(Real& out, const Z& z, mpfr_rnd_t rounding) {
    mpfr_set_z(out.get(), z.get_mpz_t(), rounding);
}

inline Interval exact_q_interval(const Q& q) {
    Interval out;
    set_q(out.lo, q, MPFR_RNDD);
    set_q(out.hi, q, MPFR_RNDU);
    return out;
}

inline Interval mul(const Interval& a, const Interval& b) {
    std::array<Real, 4> lows, highs;
    mpfr_mul(lows[0].get(), a.lo.get(), b.lo.get(), MPFR_RNDD);
    mpfr_mul(lows[1].get(), a.lo.get(), b.hi.get(), MPFR_RNDD);
    mpfr_mul(lows[2].get(), a.hi.get(), b.lo.get(), MPFR_RNDD);
    mpfr_mul(lows[3].get(), a.hi.get(), b.hi.get(), MPFR_RNDD);
    mpfr_mul(highs[0].get(), a.lo.get(), b.lo.get(), MPFR_RNDU);
    mpfr_mul(highs[1].get(), a.lo.get(), b.hi.get(), MPFR_RNDU);
    mpfr_mul(highs[2].get(), a.hi.get(), b.lo.get(), MPFR_RNDU);
    mpfr_mul(highs[3].get(), a.hi.get(), b.hi.get(), MPFR_RNDU);
    Interval out;
    mpfr_set(out.lo.get(), lows[0].get(), MPFR_RNDD);
    mpfr_set(out.hi.get(), highs[0].get(), MPFR_RNDU);
    for (unsigned i = 1; i < 4; ++i) {
        if (mpfr_cmp(lows[i].get(), out.lo.get()) < 0)
            mpfr_set(out.lo.get(), lows[i].get(), MPFR_RNDD);
        if (mpfr_cmp(highs[i].get(), out.hi.get()) > 0)
            mpfr_set(out.hi.get(), highs[i].get(), MPFR_RNDU);
    }
    return out;
}

inline Interval add(const Interval& a, const Interval& b) {
    Interval out;
    mpfr_add(out.lo.get(), a.lo.get(), b.lo.get(), MPFR_RNDD);
    mpfr_add(out.hi.get(), a.hi.get(), b.hi.get(), MPFR_RNDU);
    return out;
}

inline Interval scale_si(const Interval& a, long coefficient) {
    Interval out;
    if (coefficient >= 0) {
        mpfr_mul_si(out.lo.get(), a.lo.get(), coefficient, MPFR_RNDD);
        mpfr_mul_si(out.hi.get(), a.hi.get(), coefficient, MPFR_RNDU);
    } else {
        mpfr_mul_si(out.lo.get(), a.hi.get(), coefficient, MPFR_RNDD);
        mpfr_mul_si(out.hi.get(), a.lo.get(), coefficient, MPFR_RNDU);
    }
    return out;
}

inline void angle_argument(Real& out, const Q& fraction, bool upper) {
    require(fraction >= 0 && fraction <= 1, "angle lies outside [0,1]");
    Real q, pi;
    set_q(q, fraction, upper ? MPFR_RNDU : MPFR_RNDD);
    mpfr_const_pi(pi.get(), upper ? MPFR_RNDU : MPFR_RNDD);
    mpfr_mul(out.get(), q.get(), pi.get(), upper ? MPFR_RNDU : MPFR_RNDD);
}

inline void sin_endpoint_lower(Real& out, const Q& f) {
    if (f == 0 || f == 1) {
        mpfr_set_ui(out.get(), 0, MPFR_RNDD);
        return;
    }
    if (f == Q(1, 2)) {
        mpfr_set_ui(out.get(), 1, MPFR_RNDD);
        return;
    }
    Real arg;
    // sin increases before pi/2 and decreases after it.
    angle_argument(arg, f, f > Q(1, 2));
    mpfr_sin(out.get(), arg.get(), MPFR_RNDD);
}

inline void sin_endpoint_upper(Real& out, const Q& f) {
    if (f == 0 || f == 1) {
        mpfr_set_ui(out.get(), 0, MPFR_RNDU);
        return;
    }
    if (f == Q(1, 2)) {
        mpfr_set_ui(out.get(), 1, MPFR_RNDU);
        return;
    }
    Real arg;
    angle_argument(arg, f, f < Q(1, 2));
    mpfr_sin(out.get(), arg.get(), MPFR_RNDU);
}

inline Interval sin_pi(const Q& a, const Q& b) {
    require(0 <= a && a <= b && b <= 1, "sin interval lies outside [0,1]");
    Real al, bl;
    sin_endpoint_lower(al, a);
    sin_endpoint_lower(bl, b);
    Interval out;
    mpfr_set(out.lo.get(), mpfr_cmp(al.get(), bl.get()) <= 0 ? al.get() : bl.get(), MPFR_RNDD);
    if (a <= Q(1, 2) && Q(1, 2) <= b) {
        mpfr_set_ui(out.hi.get(), 1, MPFR_RNDU);
    } else {
        Real au, bu;
        sin_endpoint_upper(au, a);
        sin_endpoint_upper(bu, b);
        mpfr_set(out.hi.get(), mpfr_cmp(au.get(), bu.get()) >= 0 ? au.get() : bu.get(), MPFR_RNDU);
    }
    return out;
}

inline void cos_endpoint(Real& out, const Q& f, bool angle_upper, bool result_upper) {
    if (f == 0) {
        mpfr_set_si(out.get(), 1, result_upper ? MPFR_RNDU : MPFR_RNDD);
        return;
    }
    if (f == Q(1, 2)) {
        mpfr_set_si(out.get(), 0, result_upper ? MPFR_RNDU : MPFR_RNDD);
        return;
    }
    if (f == 1) {
        mpfr_set_si(out.get(), -1, result_upper ? MPFR_RNDU : MPFR_RNDD);
        return;
    }
    Real arg;
    angle_argument(arg, f, angle_upper);
    mpfr_cos(out.get(), arg.get(), result_upper ? MPFR_RNDU : MPFR_RNDD);
}

inline Interval cos_pi(const Q& a, const Q& b) {
    require(0 <= a && a <= b && b <= 1, "cos interval lies outside [0,1]");
    Interval out;
    // cos decreases on [0,pi].
    cos_endpoint(out.lo, b, true, false);
    cos_endpoint(out.hi, a, false, true);
    return out;
}

inline Interval cosine_coefficient(const Q& rho) {
    require(rho > 0, "nonpositive rho");
    Real sqrt_lo, sqrt_hi, rho_lo, rho_hi, den_lo, den_hi;
    mpfr_sqrt_ui(sqrt_lo.get(), 3, MPFR_RNDD);
    mpfr_sqrt_ui(sqrt_hi.get(), 3, MPFR_RNDU);
    set_q(rho_lo, rho, MPFR_RNDD);
    set_q(rho_hi, rho, MPFR_RNDU);
    mpfr_mul(den_lo.get(), sqrt_lo.get(), rho_lo.get(), MPFR_RNDD);
    mpfr_mul(den_hi.get(), sqrt_hi.get(), rho_hi.get(), MPFR_RNDU);
    Interval out;
    mpfr_ui_div(out.lo.get(), 1, den_hi.get(), MPFR_RNDD);
    mpfr_ui_div(out.hi.get(), 1, den_lo.get(), MPFR_RNDU);
    return out;
}

inline Interval sine_coefficient(const Q& rho) {
    require(rho > 0, "nonpositive rho");
    return exact_q_interval(Q(1) / (3 * rho));
}

inline std::array<Interval, 3> side_displacement(const Q& rho, const Q& a, const Q& b) {
    const Interval sin_i = sin_pi(a, b), cos_i = cos_pi(a, b);
    const Interval cos_term = mul(cos_i, cosine_coefficient(rho));
    const Interval sin_term = mul(sin_i, sine_coefficient(rho));
    const std::array<std::pair<long, long>, 3> forms{{{1, 2}, {2, 1}, {1, -1}}};
    std::array<Interval, 3> out;
    for (unsigned i = 0; i < out.size(); ++i) {
        const long A = forms[i].first, C = 2 * forms[i].second - A;
        out[i] = add(scale_si(cos_term, A), scale_si(sin_term, C));
    }
    return out;
}

inline Z floor_tick(const Real& value) {
    Real scaled;
    mpfr_mul_2si(scaled.get(), value.get(), TICK_BITS, MPFR_RNDD);
    Z out;
    mpfr_get_z(out.get_mpz_t(), scaled.get(), MPFR_RNDD);
    return out;
}

inline Z ceil_tick(const Real& value) {
    Real scaled;
    mpfr_mul_2si(scaled.get(), value.get(), TICK_BITS, MPFR_RNDU);
    Z out;
    mpfr_get_z(out.get_mpz_t(), scaled.get(), MPFR_RNDU);
    return out;
}

inline Z tick() { return Z(1) << TICK_BITS; }

} // namespace hexproof
