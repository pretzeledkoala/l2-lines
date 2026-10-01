#pragma once

#include "input.hpp"
#include "io.hpp"
#include "policy.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

namespace hexproof {
namespace fs = std::filesystem;

struct Theorem {
    Coloring coloring;
    Z length;
    std::string blue_file;
};

inline bool safe_file_name(const std::string& name) {
    if (name.empty() || name == "." || name == ".." || name.front() == '.')
        return false;
    return std::all_of(name.begin(), name.end(), [](unsigned char c) {
        return std::isalnum(c) || c == '.' || c == '_' || c == '-';
    });
}

inline std::vector<std::string> theorem_words(const std::string& line) {
    std::istringstream in(line);
    std::vector<std::string> out;
    for (std::string word; in >> word;)
        out.push_back(std::move(word));
    return out;
}

inline Z theorem_integer(const std::string& text, const char* what) {
    require(!text.empty() &&
                std::all_of(text.begin(), text.end(),
                            [](unsigned char c) { return c >= '0' && c <= '9'; }) &&
                (text.size() == 1 || text.front() != '0'),
            std::string(what) + " is not canonical decimal");
    Z value;
    require(value.set_str(text, 10) == 0, std::string("invalid ") + what);
    return value;
}

inline Q theorem_rational(const std::string& text) {
    Q value;
    require(value.set_str(text, 10) == 0 && value.get_den() > 0, "invalid rational disk entry");
    value.canonicalize();
    require(value.get_str() == text, "noncanonical rational disk entry");
    return value;
}

inline Theorem parse_theorem(const std::string& text) {
    std::istringstream input(text);
    std::vector<std::string> lines;
    for (std::string line; std::getline(input, line);)
        lines.push_back(std::move(line));

    require(lines.size() >= 7, "theorem file is too short");
    const bool rational_basis = lines[0] == "HEXPROOF 6";
    const bool free_disks = lines[0] == "HEXPROOF 5" || rational_basis;
    const bool disks = lines[0] == "HEXPROOF 4" || free_disks;
    const bool scaled = lines[0] == "HEXPROOF 3" || lines[0] == "HEXPROOF 4";
    require(lines[0] == "HEXPROOF 2" || scaled || free_disks, "unsupported theorem file version");

    const auto length = theorem_words(lines[1]);
    require(length.size() == 2 && length[0] == "length", "invalid length line");
    Theorem theorem;
    theorem.coloring.disks = disks;
    theorem.coloring.free_disks = free_disks;
    theorem.coloring.rational_basis = rational_basis;
    theorem.length = theorem_integer(length[1], "theorem length");
    require(theorem.length > 0, "theorem length must be positive");

    const auto period = theorem_words(lines[2]);
    require(period.size() == 2 && period[0] == "period", "invalid period line");
    theorem.coloring.period = theorem_integer(period[1], "coloring period");

    const auto rho = theorem_words(lines[3]);
    if (rational_basis) {
        require(rho.size() == 4 && rho[0] == "basis", "invalid basis line");
        for (unsigned i = 0; i < 3; ++i)
            theorem.coloring.basis[i] = theorem_rational(rho[i+1]);
        theorem.coloring.rho = Q(1, 4);
    } else {
        require(rho.size() == 2 && rho[0] == "rho", "invalid rho line");
        theorem.coloring.rho = parse_fraction(rho[1]);
    }
    if (scaled) {
        const auto scale = theorem_words(lines[4]);
        require(scale.size() == 2 && scale[0] == "cell_scale", "invalid cell_scale line");
        theorem.coloring.cell_scale = parse_fraction(scale[1]);
        lines.erase(lines.begin() + 4);
    }
    if (disks && !free_disks) {
        require(lines[4] == "cell_shape disk", "invalid disk shape line");
        lines.erase(lines.begin() + 4);
    }

    const auto red_count = theorem_words(lines[4]);
    require(red_count.size() == 2 && red_count[0] == (free_disks ? "disks" : "reds"), "invalid reds line");
    const Z count = theorem_integer(red_count[1], "red residue count");
    require(count > 0 && count <= policy::MAX_RED_RESIDUES,
            "red residue count exceeds parser limit");
    require(mpz_fits_ulong_p(count.get_mpz_t()), "red residue count is too large");
    const std::size_t red_size = static_cast<std::size_t>(count.get_ui());
    require(lines.size() == red_size + 7, "theorem file has the wrong number of red rows");
    theorem.coloring.red.reserve(red_size);
    for (std::size_t i = 0; i < red_size; ++i) {
        const auto row = theorem_words(lines[5 + i]);
        if (free_disks) {
            require(row.size() == 3, "disk row must contain center coordinates and radius");
            theorem.coloring.rational_disks.push_back(
                {theorem_rational(row[0]), theorem_rational(row[1]), theorem_rational(row[2])});
            continue;
        }
        require(row.size() == 2, "red residue row must contain two integers");
        theorem.coloring.red.emplace_back(theorem_integer(row[0], "red residue coordinate"),
                                          theorem_integer(row[1], "red residue coordinate"));
    }

    const auto blue = theorem_words(lines[5 + red_size]);
    require(blue.size() == 2 && blue[0] == "blue" && safe_file_name(blue[1]),
            "invalid blue proof line");
    theorem.blue_file = blue[1];
    require(lines[6 + red_size] == "end", "invalid theorem file terminator");
    validate_coloring(theorem.coloring);
    return theorem;
}

inline fs::path blue_path(const fs::path& directory, const Theorem& theorem) {
    return directory / theorem.blue_file;
}

} // namespace hexproof
