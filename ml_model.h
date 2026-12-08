#pragma once

// Reversible substitution models for the native likelihood engine: DNA GTR
// and the fixed LG amino-acid matrix, both with a four-category discrete
// Gamma mixture. No topology search or external numeric library is used.
#include "dna_site_model.h"
#include <string>
#include <vector>

namespace rabbit_tree { namespace ml {

constexpr int K = 4; // discrete Gamma categories
constexpr double kMinLength = 1e-6, kMaxLength = 10;

// LG exchangeabilities and frequencies (Le & Gascuel 2008, PAML layout;
// order ARNDCQEGHILKMFPSTWYV, strict lower triangle row by row).
inline const char* amino_acids() { return "ARNDCQEGHILKMFPSTWYV"; }
inline const std::vector<double>& lg_lower() {
    static const std::vector<double> x{
        0.425093,
        0.276818,0.751878,
        0.395144,0.123954,5.076149,
        2.489084,0.534551,0.528768,0.062556,
        0.969894,2.807908,1.695752,0.523386,0.084808,
        1.038545,0.363970,0.541712,5.243870,0.003499,4.128591,
        2.066040,0.390192,1.437645,0.844926,0.569265,0.267959,0.348847,
        0.358858,2.426601,4.509238,0.927114,0.640543,4.813505,0.423881,0.311484,
        0.149830,0.126991,0.191503,0.010690,0.320627,0.072854,0.044265,0.008705,0.108882,
        0.395337,0.301848,0.068427,0.015076,0.594007,0.582457,0.069673,0.044261,0.366317,4.145067,
        0.536518,6.326067,2.145078,0.282959,0.013266,3.234294,1.807177,0.296636,0.697264,0.159069,0.137500,
        1.124035,0.484133,0.371004,0.025548,0.893680,1.672569,0.173735,0.139538,0.442472,4.273607,6.312358,0.656604,
        0.253701,0.052722,0.089525,0.017416,1.105251,0.035855,0.018811,0.089586,0.682139,1.112727,2.592692,0.023918,1.798853,
        1.177651,0.332533,0.161787,0.394456,0.075382,0.624294,0.419409,0.196961,0.508851,0.078281,0.249060,0.390322,0.099849,0.094464,
        4.727182,0.858151,4.008358,1.240275,2.784478,1.223828,0.611973,1.739990,0.990012,0.064105,0.182287,0.748683,0.346960,0.361819,1.338132,
        2.139501,0.578987,2.000679,0.425860,1.143480,1.080136,0.604545,0.129836,0.584262,1.033739,0.302936,1.136863,2.020366,0.165001,0.571468,6.472279,
        0.180717,0.593607,0.045376,0.029890,0.670128,0.236199,0.077852,0.268491,0.597054,0.111660,0.619632,0.049906,0.696175,2.457121,0.095131,0.248862,0.140825,
        0.218959,0.314440,0.612025,0.135107,1.165532,0.257336,0.120037,0.054679,5.306834,0.232523,0.299648,0.131932,0.481306,7.803902,0.089613,0.400547,0.245841,3.151815,
        2.547870,0.170887,0.083688,0.037967,1.959291,0.210332,0.245034,0.076701,0.119013,10.649107,1.702745,0.185202,1.898718,0.654683,0.296501,0.098369,2.188158,0.189510,0.249313};
    return x;
}
inline const std::vector<double>& lg_frequencies() {
    static const std::vector<double> x{
        0.07906592,0.05594094,0.04197696,0.05305195,0.01293699,0.04076696,0.07158593,0.05733694,0.02235498,0.06215694,
        0.0990809,0.06459994,0.02295098,0.04230196,0.04403996,0.06119694,0.05328695,0.01206599,0.03415497,0.06914693};
    return x;
}

struct Model {
    int S = 0;
    std::vector<double> pi;       // S
    std::vector<double> exchange; // S*S symmetric, zero diagonal, unnormalized input
    double alpha = 1;
    std::vector<double> lambda;   // S eigenvalues of the normalized generator
    std::vector<double> V;        // V[a*S+k] = U[a][k]/sqrt(pi_a)
    std::vector<double> W;        // W[k*S+b] = U[b][k]*sqrt(pi_b)
    std::array<double, K> rates{};

    Model() = default;
    Model(std::vector<double> frequencies, std::vector<double> symmetric, double shape)
        : S(int(frequencies.size())), pi(std::move(frequencies)), exchange(std::move(symmetric)) {
        if (S < 2 || exchange.size() != size_t(S) * S) throw std::invalid_argument("Invalid model dimensions");
        double total = 0;
        for (double value : pi) {
            if (!(value > 0) || !std::isfinite(value)) throw std::invalid_argument("Frequencies must be positive");
            total += value;
        }
        for (auto& value : pi) value /= total;
        for (int a = 0; a < S; ++a) for (int b = a + 1; b < S; ++b) {
            const double x = exchange[a*S+b];
            if (!(x > 0) || !std::isfinite(x) || x != exchange[b*S+a])
                throw std::invalid_argument("Exchangeabilities must be symmetric and positive");
        }
        diagonalize();
        set_alpha(shape);
    }
    static Model gtr(const std::array<double,4>& frequencies, const std::array<double,6>& rates, double shape) {
        std::vector<double> x(16, 0);
        for (int i = 0, k = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j, ++k) x[4*i+j] = x[4*j+i] = rates[k];
        return Model(std::vector<double>(frequencies.begin(), frequencies.end()), x, shape);
    }
    static Model lg(const std::vector<double>& frequencies, double shape) {
        std::vector<double> x(400, 0);
        const auto& lower = lg_lower();
        for (int i = 1, k = 0; i < 20; ++i) for (int j = 0; j < i; ++j, ++k) x[20*i+j] = x[20*j+i] = lower[k];
        return Model(frequencies, x, shape);
    }
    void set_alpha(double shape) {
        if (!(shape > 0) || !std::isfinite(shape)) throw std::invalid_argument("Gamma shape must be positive");
        alpha = shape;
        auto means = site::detail::gamma_means(alpha);
        for (int c = 0; c < K; ++c) rates[c] = means[c];
    }
    // Row-major P[a*S+b] = P(a -> b | t*rate). Negative roundoff is clamped.
    void transition(double t, double rate, double* p) const {
        std::vector<double> scaled(size_t(S) * S);
        for (int k = 0; k < S; ++k) {
            const double e = std::exp(lambda[k] * t * rate);
            for (int a = 0; a < S; ++a) scaled[a*S+k] = V[a*S+k] * e;
        }
        for (int a = 0; a < S; ++a) for (int b = 0; b < S; ++b) {
            double sum = 0;
            for (int k = 0; k < S; ++k) sum += scaled[a*S+k] * W[k*S+b];
            p[a*S+b] = sum > 0 ? sum : 0;
        }
    }

private:
    void diagonalize() {
        const int n = S;
        std::vector<double> a(size_t(n) * n, 0), u(size_t(n) * n, 0), root(n);
        double mean = 0;
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) mean += pi[i] * exchange[i*n+j] * pi[j];
        if (!(mean > 0)) throw std::invalid_argument("Invalid mean substitution rate");
        for (int i = 0; i < n; ++i) { root[i] = std::sqrt(pi[i]); u[i*n+i] = 1; }
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) if (i != j) {
            const double x = exchange[i*n+j] / mean;
            a[i*n+j] = root[i] * x * root[j];
            a[i*n+i] -= x * pi[j];
        }
        // Cyclic Jacobi rotations on the symmetric similarity transform.
        for (int sweep = 0; sweep < 200; ++sweep) {
            double off = 0, scale = 0;
            for (int i = 0; i < n; ++i) { scale = std::max(scale, std::abs(a[i*n+i])); for (int j = i + 1; j < n; ++j) off += a[i*n+j] * a[i*n+j]; }
            if (std::sqrt(off) <= 1e-15 * scale) break;
            if (sweep == 199) throw std::runtime_error("Eigendecomposition failed to converge");
            for (int p = 0; p < n; ++p) for (int q = p + 1; q < n; ++q) {
                if (std::abs(a[p*n+q]) < 1e-300) continue;
                const double tau = (a[q*n+q] - a[p*n+p]) / (2 * a[p*n+q]);
                const double t = std::copysign(1.0, tau) / (std::abs(tau) + std::hypot(1.0, tau));
                const double c = 1 / std::sqrt(1 + t * t), s = t * c;
                for (int i = 0; i < n; ++i) {
                    const double ip = a[i*n+p], iq = a[i*n+q];
                    a[i*n+p] = c * ip - s * iq; a[i*n+q] = s * ip + c * iq;
                }
                for (int i = 0; i < n; ++i) {
                    const double pi_ = a[p*n+i], qi = a[q*n+i];
                    a[p*n+i] = c * pi_ - s * qi; a[q*n+i] = s * pi_ + c * qi;
                }
                for (int i = 0; i < n; ++i) {
                    const double ip = u[i*n+p], iq = u[i*n+q];
                    u[i*n+p] = c * ip - s * iq; u[i*n+q] = s * ip + c * iq;
                }
            }
        }
        lambda.resize(n); V.resize(size_t(n) * n); W.resize(size_t(n) * n);
        int stationary = 0;
        for (int k = 0; k < n; ++k) {
            lambda[k] = a[k*n+k];
            if (lambda[k] > lambda[stationary]) stationary = k;
        }
        // The stationary direction is known exactly; remove its roundoff.
        lambda[stationary] = 0;
        double sign = u[0*n+stationary] < 0 ? -1 : 1;
        for (int i = 0; i < n; ++i) u[i*n+stationary] = sign * root[i];
        for (int k = 0; k < n; ++k) {
            if (k != stationary && !(lambda[k] < 0)) throw std::runtime_error("Invalid nonstationary eigenvalue");
            for (int i = 0; i < n; ++i) { V[i*n+k] = u[i*n+k] / root[i]; W[k*n+i] = u[i*n+k] * root[i]; }
        }
    }
};

}} // namespace rabbit_tree::ml
