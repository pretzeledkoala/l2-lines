#pragma once

#include "input.hpp"
#include "policy.hpp"

namespace hexproof {

inline void verify_red_separation(const Coloring& coloring) {
    if (coloring.free_disks) {
        Q lower_factor = 3 * coloring.rho * coloring.rho / 2;
        if (coloring.rational_basis) {
            const auto& a = coloring.basis[0];
            const auto& b = coloring.basis[1];
            const auto& c = coloring.basis[2];
            lower_factor = 1 / (1/(a*a) + b*b/(a*a*c*c) + 1/(c*c));
        }
        Z bound = 1;
        while (lower_factor * Q(coloring.period * coloring.period * bound * bound) <= 4) {
            ++bound;
            require(bound <= policy::MAX_RED_LIFT, "rational disk lift bound exceeds limit");
        }
        const auto& disks = coloring.rational_disks;
        for (std::size_t i = 0; i < disks.size(); ++i)
            for (std::size_t j = i; j < disks.size(); ++j)
                for (Z s = -bound; s <= bound; ++s)
                    for (Z t = -bound; t <= bound; ++t) {
                        if (i == j && s == 0 && t == 0) continue;
                        const Q dq = disks[i].q - disks[j].q + Q(coloring.period * s);
                        const Q dr = disks[i].r - disks[j].r + Q(coloring.period * t);
                        Q distance_squared = 3 * coloring.rho * coloring.rho * (dq*dq + dq*dr + dr*dr);
                        if (coloring.rational_basis) {
                            const Q x = coloring.basis[0]*dq + coloring.basis[1]*dr;
                            const Q y = coloring.basis[2]*dr;
                            distance_squared = x*x+y*y;
                        }
                        const Q sum = disks[i].radius + disks[j].radius;
                        const Q required = 1 + sum;
                        const Q near = 1 - sum;
                        require(distance_squared > required * required || distance_squared < near * near,
                                "rational disk separation inequality fails");
                    }
        return;
    }
    // Hex-center distance: d^2 = 3 rho^2 (dq^2 + dq*dr + dr^2).
    // Same-color closed hexagons are disjoint at unit distance if this center distance
    // is strictly larger than (1 + cell diameter)^2.
    const Q diameter = 2 * coloring.rho * coloring.cell_scale;
    const Q threshold = (1 + diameter) * (1 + diameter);

    // If a lift lies outside [-B,B]^2, one axial coordinate has magnitude at least P*B+1.
    // q^2 + qr + r^2 >= max(q^2,r^2)/2 gives this conservative tail bound.
    Z required_bound = 1;
    for (;; ++required_bound) {
        require(required_bound <= policy::MAX_RED_LIFT,
                "red lift bound search exceeds parser safety limit");
        const Z coordinate = coloring.period * required_bound + 1;
        const Q tail_form(coordinate * coordinate, Z(2));
        if (3 * coloring.rho * coloring.rho * tail_form > threshold)
            break;
    }

    for (std::size_t i = 0; i < coloring.red.size(); ++i)
        for (std::size_t j = 0; j < coloring.red.size(); ++j)
            for (Z s = -required_bound; s <= required_bound; ++s)
                for (Z t = -required_bound; t <= required_bound; ++t) {
                    if (i == j && s == 0 && t == 0)
                        continue;
                    const Z dq = coloring.red[i].first - coloring.red[j].first + coloring.period * s;
                    const Z dr = coloring.red[i].second - coloring.red[j].second + coloring.period * t;
                    const Z form = dq * dq + dq * dr + dr * dr;
                    require(3 * coloring.rho * coloring.rho * Q(form) > threshold,
                            "red unit-distance separation inequality fails");
                }
}

} // namespace hexproof
