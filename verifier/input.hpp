#pragma once

#include "arithmetic.hpp"

#include <set>
#include <string>
#include <utility>
#include <vector>

namespace hexproof {

struct RationalDisk {
    Q q, r, radius;
};

struct Coloring {
    Z period;
    Q rho;
    Q cell_scale = 1;
    bool disks = false;
    bool free_disks = false;
    bool rational_basis = false;
    std::array<Q, 3> basis;
    std::vector<RationalDisk> rational_disks;
    std::vector<std::pair<Z, Z>> red;
    std::set<std::pair<Z, Z>> red_set;

    bool is_red(const Z& q, const Z& r) const {
        return red_set.count({mod(q, period), mod(r, period)}) != 0;
    }
};

inline void validate_coloring(Coloring& coloring) {
    require(coloring.period > 0, "coloring period must be positive");
    require(coloring.rho > 0 && coloring.rho < Q(1, 2), "coloring rho must lie in (0,1/2)");
    require(coloring.cell_scale > 0 && coloring.rho * coloring.cell_scale < Q(1, 2),
            "scaled cell radius must lie in (0,1/2)");
    if (coloring.free_disks) {
        if (coloring.rational_basis)
            require(coloring.basis[0] > 0 && coloring.basis[2] > 0, "degenerate disk basis");
        require(coloring.disks && !coloring.rational_disks.empty(), "missing rational disks");
        for (const auto& disk : coloring.rational_disks) {
            require(disk.q >= 0 && disk.q < Q(coloring.period) &&
                        disk.r >= 0 && disk.r < Q(coloring.period),
                    "disk center lies outside one period");
            require(disk.radius > 0 && disk.radius < Q(1, 2),
                    "disk radius must lie in (0,1/2)");
        }
        return;
    }
    require(!coloring.red.empty(), "coloring has no red residues");
    for (const auto& cell : coloring.red) {
        require(cell.first >= 0 && cell.first < coloring.period && cell.second >= 0 &&
                    cell.second < coloring.period,
                "red residue lies outside one period");
        require(coloring.red_set.insert(cell).second, "duplicate red residue");
    }
}

} // namespace hexproof
