#pragma once

#include "arithmetic.hpp"
#include "policy.hpp"

#include <lzma.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

namespace hexproof {
namespace fs = std::filesystem;

inline std::string read_text_file(const fs::path& path,
                                  std::uint64_t limit = policy::MAX_THEOREM_BYTES) {
    std::ifstream in(path, std::ios::binary);
    require(static_cast<bool>(in), "cannot open " + path.string());
    in.seekg(0, std::ios::end);
    const auto end = in.tellg();
    require(end >= 0 && static_cast<std::uint64_t>(end) <= limit, "text file exceeds size limit");
    in.seekg(0);
    std::string text(static_cast<std::size_t>(end), '\0');
    if (!text.empty())
        in.read(text.data(), static_cast<std::streamsize>(text.size()));
    require(static_cast<bool>(in) || in.eof(), "cannot read " + path.string());
    require(static_cast<std::size_t>(in.gcount()) == text.size() || text.empty(),
            "short read from " + path.string());
    return text;
}

class ByteSource {
  public:
    virtual ~ByteSource() = default;
    virtual std::size_t read(unsigned char* out, std::size_t capacity) = 0;
};

class RawSource final : public ByteSource {
  public:
    explicit RawSource(const fs::path& path) : in_(path, std::ios::binary) {
        require(static_cast<bool>(in_), "cannot open proof stream " + path.string());
    }

    std::size_t read(unsigned char* out, std::size_t capacity) override {
        in_.read(reinterpret_cast<char*>(out), static_cast<std::streamsize>(capacity));
        const auto n = in_.gcount();
        if (n == 0)
            require(in_.eof(), "proof stream read failure");
        return static_cast<std::size_t>(n);
    }

  private:
    std::ifstream in_;
};

class XzSource final : public ByteSource {
  public:
    explicit XzSource(const fs::path& path) : in_(path, std::ios::binary) {
        require(static_cast<bool>(in_), "cannot open xz proof stream " + path.string());
        stream_ = LZMA_STREAM_INIT;
        const auto rc = lzma_stream_decoder(&stream_, UINT64_MAX, LZMA_CONCATENATED);
        require(rc == LZMA_OK, "cannot initialize xz decoder");
    }

    ~XzSource() override { lzma_end(&stream_); }

    std::size_t read(unsigned char* out, std::size_t capacity) override {
        if (finished_)
            return 0;
        stream_.next_out = out;
        stream_.avail_out = capacity;
        while (stream_.avail_out != 0) {
            if (stream_.avail_in == 0 && !input_eof_) {
                in_.read(reinterpret_cast<char*>(input_.data()),
                         static_cast<std::streamsize>(input_.size()));
                const auto n = in_.gcount();
                if (n == 0) {
                    require(in_.eof(), "xz proof stream read failure");
                    input_eof_ = true;
                } else {
                    stream_.next_in = input_.data();
                    stream_.avail_in = static_cast<std::size_t>(n);
                }
            }
            const auto action = input_eof_ ? LZMA_FINISH : LZMA_RUN;
            const auto rc = lzma_code(&stream_, action);
            if (rc == LZMA_STREAM_END) {
                finished_ = true;
                require(input_eof_ && stream_.avail_in == 0, "trailing data after xz stream");
                break;
            }
            require(rc == LZMA_OK, "xz proof stream is corrupt");
            if (input_eof_ && stream_.avail_in == 0 && stream_.avail_out == capacity)
                throw std::runtime_error("truncated xz proof stream");
            if (stream_.avail_out == 0)
                break;
        }
        return capacity - stream_.avail_out;
    }

  private:
    std::ifstream in_;
    lzma_stream stream_ = LZMA_STREAM_INIT;
    std::array<unsigned char, 1 << 16> input_{};
    bool input_eof_ = false;
    bool finished_ = false;
};

class Reader {
  public:
    explicit Reader(std::unique_ptr<ByteSource> source,
                    std::uint64_t byte_limit = policy::MAX_DECODED_PROOF_BYTES)
        : source_(std::move(source)), byte_limit_(byte_limit) {}

    static Reader open(const fs::path& path) {
        if (path.extension() == ".xz")
            return Reader(std::make_unique<XzSource>(path));
        return Reader(std::make_unique<RawSource>(path));
    }

    unsigned one() {
        if (begin_ == end_)
            refill();
        require(begin_ != end_, "truncated proof stream");
        ++bytes_;
        require(bytes_ <= byte_limit_, "decoded proof stream exceeds size limit");
        return buffer_[begin_++];
    }

    std::string raw(std::size_t count) {
        std::string out(count, '\0');
        for (std::size_t i = 0; i < count; ++i)
            out[i] = static_cast<char>(one());
        return out;
    }

    void uvar_into(Z& out) {
        std::uint64_t small = 0;
        bool promoted = false;
        unsigned shift = 0;
        for (unsigned i = 0; i < policy::MAX_VARINT_BYTES; ++i) {
            const unsigned byte = one(), payload = byte & 0x7f;
            if (!promoted && shift < 64 && payload <= (UINT64_MAX >> shift)) {
                small |= static_cast<std::uint64_t>(payload) << shift;
            } else {
                if (!promoted) {
                    mpz_import(out.get_mpz_t(), 1, -1, sizeof small, 0, 0, &small);
                    promoted = true;
                }
                out += Z(payload) << shift;
            }
            if ((byte & 0x80) == 0) {
                require(i == 0 || payload != 0, "noncanonical proof varint");
                if (!promoted)
                    mpz_import(out.get_mpz_t(), 1, -1, sizeof small, 0, 0, &small);
                return;
            }
            shift += 7;
        }
        throw std::runtime_error("unterminated proof varint");
    }

    Z uvar() {
        Z out;
        uvar_into(out);
        return out;
    }

    void svar_into(Z& out) {
        uvar_into(out);
        if (mpz_odd_p(out.get_mpz_t())) {
            mpz_add_ui(out.get_mpz_t(), out.get_mpz_t(), 1);
            mpz_tdiv_q_2exp(out.get_mpz_t(), out.get_mpz_t(), 1);
            mpz_neg(out.get_mpz_t(), out.get_mpz_t());
        } else {
            mpz_tdiv_q_2exp(out.get_mpz_t(), out.get_mpz_t(), 1);
        }
    }

    Z svar() {
        Z out;
        svar_into(out);
        return out;
    }

    std::uint64_t count(std::uint64_t limit, const char* what) {
        uvar_into(count_scratch_);
        require(count_scratch_ >= 0 && mpz_fits_ulong_p(count_scratch_.get_mpz_t()),
                std::string(what) + " is too large");
        const unsigned long native = count_scratch_.get_ui();
        require(static_cast<std::uint64_t>(native) <= limit, std::string(what) + " exceeds limit");
        return static_cast<std::uint64_t>(native);
    }

    void frac_into(Q& value) {
        svar_into(frac_num_);
        uvar_into(frac_den_);
        require(frac_den_ > 0, "nonpositive proof rational denominator");
        // The format caps denominators before narrowing. This is a parser bound,
        // not proof arithmetic: all resulting values remain GMP rationals.
        static const Z max_denominator = policy::MAX_RATIONAL_DENOMINATOR;
        require(frac_den_ <= max_denominator, "proof rational denominator exceeds format limit");
        const unsigned long d = frac_den_.get_ui();
        const unsigned long remainder = mpz_fdiv_ui(frac_num_.get_mpz_t(), d);
        require(std::gcd(remainder, d) == 1, "noncanonical proof rational");

        // Positive denominator plus coprime numerator/denominator is canonical,
        // so the GMP rational can be populated without a normalization pass.
        mpq_set_num(value.get_mpq_t(), frac_num_.get_mpz_t());
        mpq_set_den(value.get_mpq_t(), frac_den_.get_mpz_t());
    }

    Q frac() {
        Q value;
        frac_into(value);
        return value;
    }

    bool eof() {
        if (begin_ != end_)
            return false;
        refill();
        return begin_ == end_;
    }

    std::uint64_t bytes_read() const { return bytes_; }

  private:
    std::unique_ptr<ByteSource> source_;
    std::array<unsigned char, 1 << 16> buffer_{};
    std::size_t begin_ = 0, end_ = 0;
    std::uint64_t bytes_ = 0, byte_limit_;
    Z count_scratch_, frac_num_, frac_den_;

    void refill() {
        begin_ = 0;
        end_ = source_->read(buffer_.data(), buffer_.size());
    }
};

} // namespace hexproof
