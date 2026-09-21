#pragma once

#include <cstdint>

namespace hexproof::policy {

// These limits protect parsing and resource use. They are not mathematical
// premises of the theorem.
constexpr std::uint64_t MAX_THEOREM_BYTES = 1ULL << 24;
constexpr std::uint64_t MAX_DECODED_PROOF_BYTES = 8ULL << 30;
constexpr std::uint64_t MAX_BLUE_PIECES = 4096;
constexpr std::uint64_t MAX_BLUE_NODES = 150000000;
constexpr unsigned long MAX_COVER_WITNESSES = 1UL << 20;
constexpr unsigned long MAX_RED_RESIDUES = 1UL << 20;
constexpr unsigned long MAX_RED_LIFT = 1024;
constexpr unsigned MAX_PROOF_DEPTH = 512;
constexpr unsigned MAX_VARINT_BYTES = 4096;
constexpr unsigned long MAX_RATIONAL_DENOMINATOR = (1UL << 63) - 1;

} // namespace hexproof::policy
