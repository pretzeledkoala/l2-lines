#pragma once

#include "input.hpp"
#include "interval.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <cstdint>
#include <string>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

namespace hexproof {

struct DisplacementTicks {
    std::array<Z, 3> lo;
    std::array<Z, 3> hi;
};

struct CoverWitness {
    unsigned segment;
    Z k;
    std::uint64_t red_index;
    Z row_lift;
};

struct FrameGeometry {
    std::array<Z, 3> q_side;
    std::array<Z, 3> r_side;
    std::vector<std::pair<Z, Z>> local_red;
    std::array<Q, 2> cart_q{};
    std::array<Q, 2> cart_r{};
};

using ThetaKey = std::array<std::uint64_t, 4>;

class Geometry {
  public:
    Geometry(const Coloring& coloring, const Z& length) : coloring_(coloring), length_(length) {}

    FrameGeometry prepare(const Frame& frame) {
        cache_.clear();
        const Frame inverse = frame.inverse();
        FrameGeometry prepared{
            local_q_side_coefficients(frame), local_r_side_coefficients(frame), {}};
        if (coloring_.disks) {
            prepared.q_side = {2 * frame.qu + frame.ru, 3 * frame.ru, Z(0)};
            prepared.r_side = {2 * frame.qh + frame.rh, 3 * frame.rh, Z(0)};
        }
        if (coloring_.rational_basis) {
            const auto& b = coloring_.basis;
            prepared.cart_q = {b[0]*Q(frame.qu)+b[1]*Q(frame.ru), b[2]*Q(frame.ru)};
            prepared.cart_r = {b[0]*Q(frame.qh)+b[1]*Q(frame.rh), b[2]*Q(frame.rh)};
        }
        prepared.local_red.reserve(coloring_.red.size());
        for (const auto& red : coloring_.red) {
            const Z q = inverse.qu * red.first + inverse.qh * red.second;
            const Z r = inverse.ru * red.first + inverse.rh * red.second;
            prepared.local_red.emplace_back(mod(q, coloring_.period), mod(r, coloring_.period));
        }
        return prepared;
    }

    const DisplacementTicks& displacement(const Q& a, const Q& b) {
        const ThetaKey key = theta_key(a, b);
        auto found = cache_.find(key);
        if (found != cache_.end())
            return found->second;
        auto intervals = coloring_.rational_basis
            ? std::array<Interval, 3>{cos_pi(a, b), sin_pi(a, b), exact_q_interval(Q(0))}
            : side_displacement(coloring_.rho, a, b);
        if (coloring_.disks && !coloring_.rational_basis) {
            intervals[0] = intervals[1];
            intervals[1] = mul(sin_pi(a, b), exact_q_interval(Q(2) / coloring_.rho));
            intervals[2] = exact_q_interval(Q(0));
        }
        DisplacementTicks ticks;
        for (unsigned m = 0; m < 3; ++m) {
            ticks.lo[m] = floor_tick(intervals[m].lo);
            ticks.hi[m] = ceil_tick(intervals[m].hi);
        }
        return cache_.emplace(key, std::move(ticks)).first->second;
    }

    void verify_hit(const FrameGeometry& frame, const DomainView& domain,
                    const DisplacementTicks& displacement, const Z& k, const Z& center_q,
                    const Z& center_r) const {
        require(k >= 0 && k < length_, "Hit iterate lies outside [0,N)");
        if (coloring_.free_disks) {
            const Z count(static_cast<unsigned long>(coloring_.rational_disks.size()));
            const Z index = mod(center_q, count);
            const auto& disk = coloring_.rational_disks[index.get_ui()];
            const Q cq = disk.q + Q(coloring_.period * floor_div(center_q, count));
            const Q cr = disk.r + Q(coloring_.period * center_r);
            if (coloring_.rational_basis) {
                const auto& b = coloring_.basis;
                const std::array<Q, 2> center{b[0]*cq+b[1]*cr, b[2]*cr};
                std::array<Q, 2> extent;
                for (unsigned m = 0; m < 2; ++m) {
                    const Q& aq = frame.cart_q[m];
                    const Q& ar = frame.cart_r[m];
                    const Q lo = aq*(aq >= 0 ? *domain.q0 : *domain.q1)
                               + ar*(ar >= 0 ? *domain.r0 : *domain.r1)
                               + Q(k*displacement.lo[m]) / Q(tick()) - center[m];
                    const Q hi = aq*(aq >= 0 ? *domain.q1 : *domain.q0)
                               + ar*(ar >= 0 ? *domain.r1 : *domain.r0)
                               + Q(k*displacement.hi[m]) / Q(tick()) - center[m];
                    extent[m] = std::max(Q(abs(lo)), Q(abs(hi)));
                }
                require(extent[0]*extent[0]+extent[1]*extent[1] <= disk.radius*disk.radius,
                        "Hit fails the rational basis disk inequality");
                return;
            }
            const std::array<Q, 2> center{2*cq+cr, 3*cr};
            const Z one = tick();
            std::array<Q, 2> extent;
            for (unsigned m = 0; m < 2; ++m) {
                const auto [lo, hi] = affine_tick_bounds(frame.q_side[m], frame.r_side[m], domain, one);
                const Q lower = Q(lo + k*displacement.lo[m]) - center[m]*Q(one);
                const Q upper = Q(hi + k*displacement.hi[m]) - center[m]*Q(one);
                extent[m] = std::max(Q(abs(lower)), Q(abs(upper)));
            }
            const Q squared = 3*extent[0]*extent[0] + extent[1]*extent[1];
            require(coloring_.rho*coloring_.rho*squared <= 4*disk.radius*disk.radius*Q(one*one),
                    "Hit fails the rational disk inequality");
            return;
        }
        require(coloring_.is_red(center_q, center_r),
                "Hit center is not red: (" + center_q.get_str() + "," + center_r.get_str() + ")");
        const auto& aq = frame.q_side;
        const auto& ar = frame.r_side;
        const std::array<Z, 3> center{
            {center_q + 2 * center_r, 2 * center_q + center_r, center_q - center_r}};
        const Z one = tick();
        if (coloring_.disks) {
            const std::array<Z, 2> disk_center{2 * center_q + center_r, 3 * center_r};
            std::array<Z, 2> extent;
            for (unsigned m = 0; m < 2; ++m) {
                const auto [space_lo, space_hi] = affine_tick_bounds(aq[m], ar[m], domain, one);
                const Z lower = space_lo + k * displacement.lo[m] - disk_center[m] * one;
                const Z upper = space_hi + k * displacement.hi[m] - disk_center[m] * one;
                extent[m] = std::max(Z(abs(lower)), Z(abs(upper)));
            }
            const Z squared = 3 * extent[0] * extent[0] + extent[1] * extent[1];
            require(Q(squared) <= 4 * coloring_.cell_scale * coloring_.cell_scale * Q(one * one),
                    "Hit fails the disk inequality");
            return;
        }
        const Z radius = floor_scaled(coloring_.cell_scale, one);
        for (unsigned m = 0; m < 3; ++m) {
            const auto [space_lo, space_hi] = affine_tick_bounds(aq[m], ar[m], domain, one);
            const Z lower = space_lo + k * displacement.lo[m] - center[m] * one;
            const Z upper = space_hi + k * displacement.hi[m] - center[m] * one;
            require(lower >= -radius && upper <= radius,
                    "Hit fails one of the three hexagon inequalities");
        }
    }

    void verify_cover(const FrameGeometry& frame, const DomainView& domain,
                      const DisplacementTicks& displacement,
                      std::span<const CoverWitness> witnesses) const {
        require(!coloring_.disks, "Cover is not defined for disk cells");
        require(*domain.q0 == 0 && *domain.q1 == Q(coloring_.period),
                "Cover terminal must span one local q period");
        require(!witnesses.empty(), "Cover terminal has no witnesses");
        const Z one = tick(), period_tick = coloring_.period * one;
        const Z h_lo = floor_scaled(*domain.r0, one), h_hi = ceil_scaled(*domain.r1, one);
        std::vector<std::pair<Z, Z>> projected;
        projected.reserve(witnesses.size());

        for (const CoverWitness& witness : witnesses) {
            require(witness.segment <= 1, "Cover segment is not 0 or 1");
            require(witness.k >= 0 && witness.k < length_, "Cover iterate lies outside [0,N)");
            require(witness.red_index < frame.local_red.size(), "Cover red index is out of range");
            const auto interval = cover_interval(frame, displacement, witness, h_lo, h_hi);
            projected.push_back(project_periodic(interval, witness.segment, period_tick));
        }

        std::sort(projected.begin(), projected.end());
        Z reach = 0;
        for (const auto& interval : projected) {
            require(interval.first <= reach, "Cover witnesses leave a gap");
            if (interval.second > reach)
                reach = interval.second;
        }
        require(reach >= period_tick, "Cover witnesses do not cover one local q period");
    }

  private:
    const Coloring& coloring_;
    Z length_;
    std::map<ThetaKey, DisplacementTicks> cache_;

    std::pair<Z, Z> cover_interval(const FrameGeometry& frame,
                                   const DisplacementTicks& displacement,
                                   const CoverWitness& witness, const Z& h_lo,
                                   const Z& h_hi) const {
        const auto& [red_u, red_h] = frame.local_red[witness.red_index];
        const Z center_r = red_h + witness.row_lift * coloring_.period;
        const Z one = tick();
        const Z radius = floor_scaled(coloring_.cell_scale, one);
        bool have_bounds = false;
        Z u_lo = 0, u_hi = 0;
        for (unsigned m = 0; m < 3; ++m) {
            const Z h0 = frame.r_side[m] * h_lo, h1 = frame.r_side[m] * h_hi;
            const Z bound_lo = std::min(h0, h1), bound_hi = std::max(h0, h1);
            const Z red_tick = frame.q_side[m] * red_u * one;
            const Z center_tick = frame.r_side[m] * center_r * one;
            // This is the outward-rounded interval on which this witness works.
            const Z s_lo = bound_lo + witness.k * displacement.lo[m] - red_tick - center_tick;
            const Z s_hi = bound_hi + witness.k * displacement.hi[m] - red_tick - center_tick;
            if (frame.q_side[m] > 0) {
                const Z lo = ceil_div(-radius - s_lo, frame.q_side[m]);
                const Z hi = floor_div(radius - s_hi, frame.q_side[m]);
                if (!have_bounds || lo > u_lo)
                    u_lo = lo;
                if (!have_bounds || hi < u_hi)
                    u_hi = hi;
                have_bounds = true;
            } else if (frame.q_side[m] < 0) {
                const Z a = -frame.q_side[m];
                const Z lo = ceil_div(s_hi - radius, a);
                const Z hi = floor_div(radius + s_lo, a);
                if (!have_bounds || lo > u_lo)
                    u_lo = lo;
                if (!have_bounds || hi < u_hi)
                    u_hi = hi;
                have_bounds = true;
            } else {
                require(s_lo >= -radius && s_hi <= radius,
                        "Cover transverse hexagon inequality fails");
            }
        }
        require(have_bounds && u_lo <= u_hi, "Cover witness has no admissible transverse interval");
        return {std::move(u_lo), std::move(u_hi)};
    }

    static std::pair<Z, Z> project_periodic(const std::pair<Z, Z>& interval, unsigned segment,
                                            const Z& period_tick) {
        const Z quotient_lo = floor_div(interval.first, period_tick);
        const Z quotient_hi = floor_div(interval.second, period_tick);
        require(quotient_hi == quotient_lo || quotient_hi == quotient_lo + 1,
                "Cover witness spans more than two period segments");
        const Z residue_lo = interval.first - quotient_lo * period_tick;
        Z lo, hi;
        if (quotient_lo == quotient_hi) {
            require(segment == 0, "Cover modular segment does not match witness interval");
            lo = residue_lo;
            hi = interval.second - quotient_hi * period_tick;
        } else if (segment == 0) {
            lo = residue_lo;
            hi = period_tick;
        } else {
            lo = 0;
            hi = interval.second - quotient_hi * period_tick;
        }
        require(0 <= lo && lo <= hi && hi <= period_tick, "Cover projection leaves one period");
        return {std::move(lo), std::move(hi)};
    }

    static ThetaKey theta_key(const Q& a, const Q& b) {
        // Parser bounds plus 0 <= theta <= 1 make all four values fit uint64_t.
        require(a >= 0 && a <= 1 && b >= 0 && b <= 1, "angle cache key leaves [0,1]");
        require(mpz_fits_ulong_p(a.get_num().get_mpz_t()) &&
                    mpz_fits_ulong_p(a.get_den().get_mpz_t()) &&
                    mpz_fits_ulong_p(b.get_num().get_mpz_t()) &&
                    mpz_fits_ulong_p(b.get_den().get_mpz_t()),
                "angle cache key exceeds native parser bound");
        return {{static_cast<std::uint64_t>(a.get_num().get_ui()),
                 static_cast<std::uint64_t>(a.get_den().get_ui()),
                 static_cast<std::uint64_t>(b.get_num().get_ui()),
                 static_cast<std::uint64_t>(b.get_den().get_ui())}};
    }
};

} // namespace hexproof
