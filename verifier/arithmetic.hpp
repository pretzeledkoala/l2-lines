#pragma once

#include <gmpxx.h>

#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace hexproof {

using Z = mpz_class;
using Q = mpq_class;

inline void require(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

inline void require(bool condition, const std::string& message) {
    if (!condition)
        throw std::runtime_error(message);
}

inline Z floor_div(const Z& a, const Z& b) {
    require(b != 0, "division by zero");
    Z q;
    mpz_fdiv_q(q.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return q;
}

inline Z ceil_div(const Z& a, const Z& b) {
    require(b != 0, "division by zero");
    Z q;
    mpz_cdiv_q(q.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return q;
}

inline Z mod(const Z& a, const Z& modulus) {
    require(modulus > 0, "nonpositive modulus");
    Z r;
    mpz_mod(r.get_mpz_t(), a.get_mpz_t(), modulus.get_mpz_t());
    return r;
}

inline Z floor_scaled(const Q& value, const Z& scale) {
    return floor_div(value.get_num() * scale, value.get_den());
}

inline Z ceil_scaled(const Q& value, const Z& scale) {
    return ceil_div(value.get_num() * scale, value.get_den());
}

inline Q parse_fraction(const std::string& text) {
    const auto slash = text.find('/');
    require(slash != std::string::npos && text.find('/', slash + 1) == std::string::npos,
            "fraction must be n/d");
    const std::string ns = text.substr(0, slash), ds = text.substr(slash + 1);
    require(!ns.empty() && !ds.empty(), "empty fraction field");
    Z n, d;
    require(n.set_str(ns, 10) == 0 && d.set_str(ds, 10) == 0, "invalid decimal fraction");
    require(d > 0, "nonpositive fraction denominator");
    Q q(n, d);
    q.canonicalize();
    require(q.get_str() == text, "fraction is not canonical n/d");
    return q;
}

struct Domain {
    Q theta0, theta1;
    Q q0, q1;
    Q r0, r1;

    bool valid() const {
        return theta0 < theta1 && q0 < q1 && r0 < r1;
    }
};

// A proof-tree child changes only one boundary.  DomainView keeps references to
// canonical GMP rationals on the recursion stack instead of copying six mpq_t
// objects at every node.  It has the same six-coordinate mathematical meaning.
struct DomainView {
    const Q *theta0, *theta1, *q0, *q1, *r0, *r1;
};

inline DomainView view(const Domain& d) {
    return {&d.theta0, &d.theta1, &d.q0, &d.q1, &d.r0, &d.r1};
}

struct Frame {
    // Canonical coloring coordinates (Q,R) from local proof coordinates (q,r):
    // Q = qu*q + qh*r, R = ru*q + rh*r.
    Z qu, qh, ru, rh;

    Z determinant() const { return qu * rh - qh * ru; }

    void require_unimodular() const {
        const Z det = determinant();
        require(det == 1 || det == -1, "proof frame is not unimodular");
    }

    Frame inverse() const {
        require_unimodular();
        const Z det = determinant();
        return {rh / det, -qh / det, -ru / det, qu / det};
    }

    std::pair<Z, Z> to_local(const Z& canonical_q, const Z& canonical_r) const {
        const Frame local = inverse();
        return {local.qu * canonical_q + local.qh * canonical_r,
                local.ru * canonical_q + local.rh * canonical_r};
    }
};

inline std::array<Z, 3> local_q_side_coefficients(const Frame& frame) {
    return {frame.qu + 2 * frame.ru, 2 * frame.qu + frame.ru, frame.qu - frame.ru};
}

inline std::array<Z, 3> local_r_side_coefficients(const Frame& frame) {
    return {frame.qh + 2 * frame.rh, 2 * frame.qh + frame.rh, frame.qh - frame.rh};
}

inline Z floor_linear_scaled(const Z& a, const Q& x, const Z& b, const Q& y,
                              const Z& scale) {
    const Z& xd = x.get_den();
    const Z& yd = y.get_den();
    if (xd == yd)
        return floor_div((a * x.get_num() + b * y.get_num()) * scale, xd);
    const Z numerator = a * x.get_num() * yd + b * y.get_num() * xd;
    return floor_div(numerator * scale, xd * yd);
}

inline Z ceil_linear_scaled(const Z& a, const Q& x, const Z& b, const Q& y,
                             const Z& scale) {
    const Z& xd = x.get_den();
    const Z& yd = y.get_den();
    if (xd == yd)
        return ceil_div((a * x.get_num() + b * y.get_num()) * scale, xd);
    const Z numerator = a * x.get_num() * yd + b * y.get_num() * xd;
    return ceil_div(numerator * scale, xd * yd);
}

inline std::pair<Z, Z> affine_tick_bounds(const Z& aq, const Z& ar, const DomainView& domain,
                                           const Z& scale) {
    const Q& q_lo = aq >= 0 ? *domain.q0 : *domain.q1;
    const Q& q_hi = aq >= 0 ? *domain.q1 : *domain.q0;
    const Q& r_lo = ar >= 0 ? *domain.r0 : *domain.r1;
    const Q& r_hi = ar >= 0 ? *domain.r1 : *domain.r0;
    return {floor_linear_scaled(aq, q_lo, ar, r_lo, scale),
            ceil_linear_scaled(aq, q_hi, ar, r_hi, scale)};
}

} // namespace hexproof
