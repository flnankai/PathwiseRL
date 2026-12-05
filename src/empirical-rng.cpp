// Scalar and spawned-seed PCG XSL-RR 128/64 and a 256-strip normal sampler. These
// reproduce the ordering of the independent Gaussian multiplier matrices
// in the reference analysis, including unused physical time clusters.
#include <Rcpp.h>
#include <cstdint>
#include <cmath>
#include <array>
#include "normal-strips.h"

namespace {
using u32 = std::uint32_t;
using u64 = std::uint64_t;

struct Word128 { u64 hi, lo; };

Word128 add(Word128 x, Word128 y) {
    const u64 lo = x.lo + y.lo;
    return {x.hi + y.hi + (lo < x.lo), lo};
}

u64 high_product(u64 a, u64 b) {
    const u64 a0 = u32(a), b0 = u32(b), a1 = a >> 32, b1 = b >> 32;
    const u64 mid = a1*b0 + ((a0*b0) >> 32);
    return a1*b1 + (mid >> 32) + ((a0*b1 + u32(mid)) >> 32);
}

u32 permute(u32 value, u32 &key, u32 multiplier) {
    const u32 input = value ^ key;
    key *= multiplier;
    const u32 word = input * key;
    return word ^ (word >> 16);
}

class Generator {
    Word128 state, increment;
    bool cached = false;
    u32 upper = 0;
    void advance() {
        const u64 hi = UINT64_C(0x2360ed051fc65da4), lo = UINT64_C(0x4385df649fccf645);
        state = add({state.hi*lo + state.lo*hi + high_product(state.lo, lo), state.lo*lo}, increment);
    }
public:
    explicit Generator(u32 seed, int child = -1) {
        std::array<u32, 4> pool;
        u32 key = 0x43b0d7e5U;
        for (int j=0; j<4; ++j) pool[j] = permute(j == 0 ? seed : 0, key, 0x931e8875U);
        for (int i=0; i<4; ++i) for (int j=0; j<4; ++j) if (i != j) {
            u32 value = 0xca01f9ddU * pool[j] - 0x4973f715U * permute(pool[i], key, 0x931e8875U);
            pool[j] = value ^ (value >> 16);
        }
        // A scalar parent is padded to four words before the child index.
        if (child >= 0) {
            for (u32 &word : pool) {
                const u32 mixed = 0xca01f9ddU * word -
                    0x4973f715U * permute(static_cast<u32>(child), key, 0x931e8875U);
                word = mixed ^ (mixed >> 16);
            }
        }
        key = 0x8b51f9ddU;
        std::array<u64, 4> words;
        for (int i=0; i<4; ++i) {
            const u32 lo = permute(pool[(2*i)%4], key, 0x58f38dedU);
            const u32 hi = permute(pool[(2*i+1)%4], key, 0x58f38dedU);
            words[i] = (u64(hi) << 32) | lo;
        }
        increment = {(words[2] << 1) | (words[3] >> 63), (words[3] << 1) | 1};
        state = add(increment, {words[0], words[1]});
        advance();
    }
    u64 next() {
        advance();
        const unsigned rotation = state.hi >> 58;
        const u64 value = state.hi ^ state.lo;
        return (value >> rotation) | (value << ((64-rotation) & 63));
    }
    u32 next32() {
        if (cached) {
            cached = false;
            return upper;
        }
        const u64 word = next();
        upper = u32(word >> 32);
        cached = true;
        return u32(word);
    }
    u32 bounded(u32 high) {
        if (high == 1U) return 0U;
        const u32 threshold = (0U - high) % high;
        for (;;) {
            const u64 product = u64(next32()) * high;
            if (u32(product) >= threshold) return u32(product >> 32);
        }
    }
    double uniform() { return double(next() >> 11) / 9007199254740992.0; }
};

class NormalStrips {
public:
    double normal(Generator &g) const {
        while (true) {
            const u64 word = g.next();
            const int j = word & 255;
            const u64 magnitude = (word >> 9) & UINT64_C(0xfffffffffffff);
            const double x = (word & 256 ? -1.0 : 1.0)*magnitude*wi_double[j];
            if (magnitude < ki_double[j]) return x;
            if (j == 0) {
                while (true) {
                    const double extra = -ziggurat_nor_inv_r * std::log1p(-g.uniform());
                    if (-2*std::log1p(-g.uniform()) > extra*extra)
                        return (magnitude & 256 ? -1 : 1)*(ziggurat_nor_r + extra);
                }
            }
            if (fi_double[j] + (fi_double[j-1]-fi_double[j])*g.uniform() < std::exp(-x*x/2)) return x;
        }
    }
};
}

// [[Rcpp::export(name = ".empirical_normals", rng = false)]]
Rcpp::NumericMatrix empirical_normals(double seed, int draws, int clusters) {
    if (seed < 0 || seed > 4294967295.0 || seed != std::floor(seed) || draws < 1 || clusters < 1)
        Rcpp::stop("Invalid seed or multiplier dimensions.");
    Generator generator(static_cast<u32>(seed));
    static const NormalStrips strips;
    Rcpp::NumericMatrix result(draws, clusters);
    for (int i=0; i<draws; ++i)
        for (int j=0; j<clusters; ++j) result(i,j) = strips.normal(generator);
    return result;
}

// [[Rcpp::export(name = ".np_stream", rng = false)]]
SEXP np_stream(double seed, int child) {
    if (!(seed >= 0 && seed <= 4294967295.0) || seed != std::floor(seed) || child < 0)
        Rcpp::stop("Invalid study stream seed or child index.");
    Rcpp::XPtr<Generator> pointer(new Generator(static_cast<u32>(seed), child), true);
    pointer.attr("class") = "pathwiserl_random_stream";
    return pointer;
}

namespace {
Rcpp::XPtr<Generator> study_stream(SEXP value) {
    if (TYPEOF(value) != EXTPTRSXP || !Rf_inherits(value, "pathwiserl_random_stream") ||
        R_ExternalPtrAddr(value) == nullptr) {
        Rcpp::stop("A live study random stream is required.");
    }
    return Rcpp::XPtr<Generator>(value);
}
}

// [[Rcpp::export(name = ".np_bounded", rng = false)]]
int np_bounded(SEXP stream, int high) {
    if (high < 1) Rcpp::stop("The upper endpoint must be positive.");
    return static_cast<int>(study_stream(stream)->bounded(static_cast<u32>(high)));
}

// [[Rcpp::export(name = ".np_uniform", rng = false)]]
Rcpp::NumericVector np_uniform(SEXP stream, int n) {
    Rcpp::XPtr<Generator> generator = study_stream(stream);
    if (n < 0) Rcpp::stop("The requested vector length must be nonnegative.");
    Rcpp::NumericVector result(n);
    for (int i = 0; i < n; ++i) result[i] = generator->uniform();
    return result;
}

// [[Rcpp::export(name = ".np_normal", rng = false)]]
Rcpp::NumericVector np_normal(SEXP stream, int n) {
    Rcpp::XPtr<Generator> generator = study_stream(stream);
    if (n < 0) Rcpp::stop("The requested vector length must be nonnegative.");
    static const NormalStrips strips;
    Rcpp::NumericVector result(n);
    for (int i = 0; i < n; ++i) result[i] = strips.normal(*generator);
    return result;
}
