#pragma once

#include "geometry.hpp"
#include "io.hpp"
#include "policy.hpp"

#include <array>
#include <cstdint>
#include <iostream>
#include <span>
#include <vector>

namespace hexproof {

constexpr unsigned OP_HIT = 0;
constexpr unsigned OP_SPLIT_THETA = 1;
constexpr unsigned OP_SPLIT_Q = 2;
constexpr unsigned OP_SPLIT_R = 3;
constexpr unsigned OP_COVER = 4;

class PieceVerifier {
  public:
    PieceVerifier(Reader& reader, const Coloring& coloring, const Z& length,
                  std::uint64_t& total_nodes)
        : reader_(reader), total_nodes_(total_nodes), geometry_(coloring, length) {}

    void verify(const Frame& frame, const Domain& root) {
        const FrameGeometry prepared = geometry_.prepare(frame);
        const DisplacementTicks& displacement = geometry_.displacement(root.theta0, root.theta1);
        verify_node(prepared, view(root), displacement, 0);
    }

  private:
    Reader& reader_;
    std::uint64_t& total_nodes_;
    Geometry geometry_;
    std::array<Q, policy::MAX_PROOF_DEPTH + 1> cuts_;
    std::array<Z, policy::MAX_PROOF_DEPTH + 1> hit_k_, hit_q_, hit_r_;
    std::vector<CoverWitness> cover_buffer_;

    void verify_node(const FrameGeometry& frame, const DomainView& domain,
                     const DisplacementTicks& displacement, unsigned depth) {
        require(depth <= policy::MAX_PROOF_DEPTH, "proof tree exceeds depth limit");
        require(++total_nodes_ <= policy::MAX_BLUE_NODES, "proof tree exceeds node limit");
        const unsigned op = reader_.one();
        if (op == OP_HIT) {
            Z& k = hit_k_[depth];
            Z& center_q = hit_q_[depth];
            Z& center_r = hit_r_[depth];
            reader_.svar_into(k);
            reader_.svar_into(center_q);
            reader_.svar_into(center_r);
            geometry_.verify_hit(frame, domain, displacement, k, center_q, center_r);
            return;
        }
        if (op == OP_COVER) {
            const std::uint64_t count =
                reader_.count(policy::MAX_COVER_WITNESSES, "Cover witness count");
            if (cover_buffer_.size() < count)
                cover_buffer_.resize(static_cast<std::size_t>(count));
            for (std::uint64_t i = 0; i < count; ++i) {
                CoverWitness& witness = cover_buffer_[static_cast<std::size_t>(i)];
                witness.segment = reader_.one();
                reader_.svar_into(witness.k);
                witness.red_index = reader_.count(policy::MAX_RED_RESIDUES, "Cover red index");
                reader_.svar_into(witness.row_lift);
            }
            geometry_.verify_cover(
                frame, domain, displacement,
                std::span<const CoverWitness>(cover_buffer_.data(), static_cast<std::size_t>(count)));
            return;
        }

        Q& cut = cuts_[depth];
        if (op == OP_SPLIT_THETA) {
            reader_.frac_into(cut);
            require(*domain.theta0 < cut && cut < *domain.theta1, "theta split is not interior");
            const DisplacementTicks& left = geometry_.displacement(*domain.theta0, cut);
            verify_node(frame, {domain.theta0, &cut, domain.q0, domain.q1, domain.r0, domain.r1},
                        left, depth + 1);
            const DisplacementTicks& right = geometry_.displacement(cut, *domain.theta1);
            verify_node(frame, {&cut, domain.theta1, domain.q0, domain.q1, domain.r0, domain.r1},
                        right, depth + 1);
            return;
        }
        if (op == OP_SPLIT_Q) {
            reader_.frac_into(cut);
            require(*domain.q0 < cut && cut < *domain.q1, "q split is not interior");
            verify_node(frame, {domain.theta0, domain.theta1, domain.q0, &cut, domain.r0, domain.r1},
                        displacement, depth + 1);
            verify_node(frame, {domain.theta0, domain.theta1, &cut, domain.q1, domain.r0, domain.r1},
                        displacement, depth + 1);
            return;
        }
        if (op == OP_SPLIT_R) {
            reader_.frac_into(cut);
            require(*domain.r0 < cut && cut < *domain.r1, "r split is not interior");
            verify_node(frame, {domain.theta0, domain.theta1, domain.q0, domain.q1, domain.r0, &cut},
                        displacement, depth + 1);
            verify_node(frame, {domain.theta0, domain.theta1, domain.q0, domain.q1, &cut, domain.r1},
                        displacement, depth + 1);
            return;
        }
        throw std::runtime_error("unknown proof opcode");
    }
};

class Kernel {
  public:
    Kernel(Reader& reader, const Coloring& coloring, const Z& length)
        : reader_(reader), coloring_(coloring), length_(length) {}

    void verify_blue() {
        require(reader_.raw(4) == "HXB1", "bad blue proof magic");
        require(reader_.count(16, "blue proof version") == 2, "unsupported blue proof version");
        const std::uint64_t pieces = reader_.count(policy::MAX_BLUE_PIECES, "angle piece count");
        require(pieces > 0, "blue proof has no angle pieces");

        Q expected_theta = 0;
        for (std::uint64_t i = 0; i < pieces; ++i) {
            Frame frame{reader_.svar(), reader_.svar(), reader_.svar(), reader_.svar()};
            Domain root{reader_.frac(), reader_.frac(), reader_.frac(),
                        reader_.frac(), reader_.frac(), reader_.frac()};
            require(root.valid(), "angle piece has an invalid root domain");
            verify_angle_piece(expected_theta, root);
            verify_spatial_root(root);

            PieceVerifier piece(reader_, coloring_, length_, nodes_seen_);
            piece.verify(frame, root);
            std::cerr << "checked angle piece " << (i + 1) << "/" << pieces
                      << " nodes=" << nodes_seen_ << "\n";
            expected_theta = root.theta1;
        }
        require(expected_theta == 1, "blue proof does not cover the full angle interval [0,1]");
        require(reader_.eof(), "trailing bytes in blue proof");
    }

    std::uint64_t nodes_seen() const { return nodes_seen_; }

  private:
    void verify_angle_piece(const Q& expected_theta, const Domain& root) const {
        // Consecutive roots have no angular gap or overlap and remain in [0,1].
        require(root.theta0 == expected_theta, "angle pieces have a gap or overlap");
        require(root.theta0 >= 0 && root.theta1 <= 1, "angle piece leaves [0,1]");
    }

    void verify_spatial_root(const Domain& root) const {
        // Every angle piece starts with one complete spatial period.
        require(root.q0 == 0 && root.q1 == Q(coloring_.period) && root.r0 == 0 &&
                    root.r1 == Q(coloring_.period),
                "angle piece does not cover one spatial period");
    }

    Reader& reader_;
    const Coloring& coloring_;
    Z length_;
    std::uint64_t nodes_seen_ = 0;
};

} // namespace hexproof
