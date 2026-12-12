#pragma once

// Independent reversible DNA-model mathematics. No topology search, fitting,
// or external numeric libraries are used here. State order is A,C,G,T.
#include "gamma_rates.h"

namespace rabbit_tree { namespace site {

using Matrix = std::array<double, 16>; // row-major

struct Transition {
    Matrix p{};
    Matrix first{};  // derivative with respect to branch length t
    Matrix second{};
};


struct Model {
    std::array<double, 4> pi;
    // AC, AG, AT, CG, CT, GT, scaled so -sum(pi_i Q_ii) = 1.
    std::array<double, 6> exchange;
    double alpha;
    std::array<double, 4> eigenvalues{};
    // Columns are orthonormal eigenvectors of sqrt(pi_i) Q_ij/sqrt(pi_j).
    std::array<std::array<double, 4>, 4> eigenvectors{};
    std::array<double, 4> gamma_rates{};

    Model(std::array<double, 4> frequencies, std::array<double, 6> rates, double shape)
        : pi(frequencies), exchange(rates), alpha(shape) {
        long double total = 0;
        for (double value : pi) {
            if (!(value > 0) || !std::isfinite(value))
                throw std::invalid_argument("DNA frequencies must be finite and positive");
            total += value;
        }
        for (auto& value : pi) {
            value = static_cast<double>(value / total);
            if (!(value > 0) || !std::isfinite(value))
                throw std::invalid_argument("Normalized DNA frequency is not representable");
        }
        for (double value : exchange)
            if (!(value > 0) || !std::isfinite(value))
                throw std::invalid_argument("GTR exchangeabilities must be finite and positive");
        if (!(alpha > 0) || !std::isfinite(alpha))
            throw std::invalid_argument("Gamma shape must be finite and positive");
        long double mean = 0;
        for (size_t i = 0, k = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j, ++k)
            mean += 2 * static_cast<long double>(exchange[k]) * pi[i] * pi[j];
        if (!(mean > 0) || !std::isfinite(mean))
            throw std::invalid_argument("Invalid GTR mean rate");
        for (auto& value : exchange) {
            value = static_cast<double>(value / mean);
            if (!(value > 0) || !std::isfinite(value))
                throw std::invalid_argument("GTR normalized rate is not representable");
        }
        for (size_t i = 0; i < 4; ++i) roots_[i] = std::sqrt(pi[i]);
        for (size_t i = 0, k = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j, ++k) {
            q_[4*i+j] = exchange[k] * pi[j];
            q_[4*j+i] = exchange[k] * pi[i];
        }
        for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j)
            if (i != j) q_[4*i+i] -= q_[4*i+j];
        diagonalize();
        gamma_rates = detail::gamma_means(alpha);
    }

    Matrix transition(double t, double rate = 1) const { return derivatives(t, rate).p; }

    Transition derivatives(double t, double rate = 1) const {
        if (!(t >= 0) || !std::isfinite(t) || !(rate >= 0) || !std::isfinite(rate))
            throw std::invalid_argument("Branch length and rate must be finite and nonnegative");
        Transition out;
        if (t == 0 || rate == 0) {
            for (size_t i = 0; i < 4; ++i) out.p[4*i+i] = 1;
            if (rate == 0) return out;
            for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j) {
                out.first[4*i+j] = q_[4*i+j] * rate;
                long double squared = 0;
                for (size_t k = 0; k < 4; ++k) squared += static_cast<long double>(q_[4*i+k]) * q_[4*k+j];
                out.second[4*i+j] = static_cast<double>(squared * rate * rate);
            }
            return out;
        }
        const double elapsed = t * rate;
        // expm1 avoids subtracting nearly equal terms on short branches.
        const bool short_branch = elapsed * -eigenvalues[3] < 0.5;
        std::array<double, 4> exponential{}, first{}, second{};
        for (size_t k = 1; k < 4; ++k) {
            const double value = std::exp(eigenvalues[k] * elapsed);
            exponential[k] = short_branch ? std::expm1(eigenvalues[k] * elapsed) : value;
            if (value == 0) { first[k] = second[k] = 0; continue; }
            const double slope = eigenvalues[k] * rate;
            first[k] = slope * value;
            second[k] = slope * slope * value;
        }
        for (size_t i = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j) {
            long double p = short_branch ? 0 : static_cast<long double>(roots_[i]) * roots_[j];
            long double d = 0, dd = 0;
            for (size_t k = 1; k < 4; ++k) {
                const long double coefficient = static_cast<long double>(eigenvectors[i][k]) * eigenvectors[j][k];
                p += coefficient * exponential[k];
                d += coefficient * first[k];
                dd += coefficient * second[k];
            }
            // Only remove negative roundoff at the boundary of probability space.
            if (p < 0 && p > -64 * std::numeric_limits<double>::epsilon()) p = 0;
            if (p < 0 || !std::isfinite(p)) throw std::runtime_error("Invalid GTR transition probability");
            const double forward = roots_[j] / roots_[i], backward = roots_[i] / roots_[j];
            out.p[4*i+j] = static_cast<double>(p * forward);
            out.p[4*j+i] = static_cast<double>(p * backward);
            out.first[4*i+j] = static_cast<double>(d * forward);
            out.first[4*j+i] = static_cast<double>(d * backward);
            out.second[4*i+j] = static_cast<double>(dd * forward);
            out.second[4*j+i] = static_cast<double>(dd * backward);
        }
        for (size_t i = 0; i < 4; ++i) {
            out.p[4*i+i] = 1;
            for (size_t j = 0; j < 4; ++j) if (i != j) {
                out.p[4*i+i] -= out.p[4*i+j];
                out.first[4*i+i] -= out.first[4*i+j];
                out.second[4*i+i] -= out.second[4*i+j];
            }
        }
        return out;
    }

private:
    Matrix q_{};
    std::array<double, 4> roots_{};

    void diagonalize() {
        long double a[4][4]{}, vectors[4][4]{};
        for (size_t i = 0; i < 4; ++i) {
            vectors[i][i] = 1;
            a[i][i] = q_[4*i+i];
        }
        for (size_t i = 0, k = 0; i < 4; ++i) for (size_t j = i + 1; j < 4; ++j, ++k)
            a[i][j] = a[j][i] = static_cast<long double>(exchange[k]) * roots_[i] * roots_[j];
        bool converged = false;
        for (int iteration = 0; iteration < 200; ++iteration) {
            size_t p = 0, q = 1;
            long double scale = 0;
            for (size_t i = 0; i < 4; ++i) {
                scale = std::max(scale, std::abs(a[i][i]));
                for (size_t j = i + 1; j < 4; ++j)
                    if (std::abs(a[i][j]) > std::abs(a[p][q])) { p = i; q = j; }
            }
            if (std::abs(a[p][q]) <= 8 * std::numeric_limits<long double>::epsilon() * scale) {
                converged = true; break;
            }
            const long double tau = (a[q][q] - a[p][p]) / (2 * a[p][q]);
            const long double tangent = std::copysign(1.0L, tau) / (std::abs(tau) + std::hypot(1.0L, tau));
            const long double c = 1 / std::sqrt(1 + tangent * tangent), s = tangent * c;
            const long double off = a[p][q];
            a[p][p] -= tangent * off;
            a[q][q] += tangent * off;
            a[p][q] = a[q][p] = 0;
            for (size_t i = 0; i < 4; ++i) if (i != p && i != q) {
                const long double ip = a[i][p], iq = a[i][q];
                a[i][p] = a[p][i] = c * ip - s * iq;
                a[i][q] = a[q][i] = s * ip + c * iq;
            }
            for (size_t i = 0; i < 4; ++i) {
                const long double vp = vectors[i][p], vq = vectors[i][q];
                vectors[i][p] = c * vp - s * vq;
                vectors[i][q] = s * vp + c * vq;
            }
        }
        if (!converged) throw std::runtime_error("GTR eigendecomposition failed to converge");
        std::array<size_t, 4> order{{0,1,2,3}};
        std::sort(order.begin(), order.end(), [&](size_t i, size_t j) { return a[i][i] > a[j][j]; });
        eigenvalues[0] = 0;
        for (size_t i = 0; i < 4; ++i) eigenvectors[i][0] = roots_[i];
        for (size_t k = 1; k < 4; ++k) {
            eigenvalues[k] = static_cast<double>(a[order[k]][order[k]]);
            if (!(eigenvalues[k] < 0)) throw std::runtime_error("Invalid nonstationary GTR eigenvalue");
            std::array<long double, 4> column;
            for (size_t i = 0; i < 4; ++i) column[i] = vectors[i][order[k]];
            // Keep the stationary vector exact and remove its numerical residue.
            for (int pass = 0; pass < 2; ++pass) for (size_t previous = 0; previous < k; ++previous) {
                long double projection = 0;
                for (size_t i = 0; i < 4; ++i) projection += column[i] * eigenvectors[i][previous];
                for (size_t i = 0; i < 4; ++i) column[i] -= projection * eigenvectors[i][previous];
            }
            long double norm = 0;
            for (auto value : column) norm += value * value;
            norm = std::sqrt(norm);
            if (!(norm > 0)) throw std::runtime_error("Degenerate GTR eigenvector");
            for (size_t i = 0; i < 4; ++i) eigenvectors[i][k] = static_cast<double>(column[i] / norm);
        }
    }
};

}} // namespace rabbit_tree::site
