#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace rabbit_tree { namespace site {

namespace detail {

// Regularized lower incomplete gamma P(a,x), using its series or the
// complementary continued fraction. Both evaluate in log scale first.
inline double gamma_p(double a, double x) {
    if (!(a > 0) || !std::isfinite(a) || !(x >= 0))
        throw std::invalid_argument("Invalid incomplete-gamma argument");
    if (x == 0) return 0;
    if (std::isinf(x)) return 1;
    constexpr int iterations = 10000;
    constexpr double eps = 4 * std::numeric_limits<double>::epsilon();
    const double exponent = a * std::log(x) - x - std::lgamma(a);
    if (x < a + 1) {
        double sum = 1 / a, term = sum, ap = a;
        for (int i = 0; i < iterations; ++i) {
            term *= x / ++ap;
            sum += term;
            if (std::abs(term) <= std::abs(sum) * eps)
                return std::min(1.0, std::max(0.0, std::exp(exponent) * sum));
        }
    } else {
        const double tiny = std::numeric_limits<double>::min() / eps;
        double b = x + 1 - a, c = 1 / tiny;
        double d = 1 / b, h = d;
        for (int i = 1; i <= iterations; ++i) {
            const double an = -double(i) * (double(i) - a);
            b += 2;
            d = an * d + b;
            if (std::abs(d) < tiny) d = std::copysign(tiny, d);
            c = b + an / c;
            if (std::abs(c) < tiny) c = std::copysign(tiny, c);
            d = 1 / d;
            const double change = d * c;
            h *= change;
            if (std::abs(change - 1) <= eps)
                return std::min(1.0, std::max(0.0, -std::expm1(exponent + std::log(h))));
        }
    }
    throw std::runtime_error("Incomplete gamma failed to converge");
}

// The three required probabilities are 1/4, 1/2 and 3/4. A bracketed search
// on log(x) remains accurate for small shape parameters and tiny quantiles.
inline double gamma_quantile(double a, double probability) {
    if (!(a > 0) || !std::isfinite(a) || !(probability > 0 && probability < 1))
        throw std::invalid_argument("Invalid gamma quantile argument");
    double high = std::max(1.0, a);
    while (gamma_p(a, high) < probability) {
        high *= 2;
        if (!std::isfinite(high)) throw std::runtime_error("Gamma quantile cannot be bracketed");
    }
    const double smallest = std::numeric_limits<double>::denorm_min();
    if (gamma_p(a, smallest) >= probability) return 0; // below representable range
    double low_log = std::log(smallest), high_log = std::log(high);
    for (int iteration = 0; iteration < 200; ++iteration) {
        const double mid_log = low_log + (high_log - low_log) / 2;
        if (mid_log == low_log || mid_log == high_log) break;
        if (gamma_p(a, std::exp(mid_log)) < probability) low_log = mid_log;
        else high_log = mid_log;
    }
    return std::exp(low_log + (high_log - low_log) / 2);
}

inline std::array<double, 4> gamma_means(double alpha) {
    if (!(alpha > 0) || !std::isfinite(alpha))
        throw std::invalid_argument("Gamma shape must be finite and positive");
    std::array<double, 4> result{};
    double previous = 0;
    for (size_t i = 0; i < 4; ++i) {
        // For Gamma(alpha, scale=1/alpha), the truncated first moment is
        // P(alpha+1, alpha*boundary). Dividing by category mass 1/4 gives:
        const double next = i == 3 ? 1 : gamma_p(alpha + 1, gamma_quantile(alpha, (i + 1) / 4.0));
        result[i] = 4 * (next - previous);
        if (!(result[i] >= 0) || !std::isfinite(result[i]))
            throw std::runtime_error("Invalid discrete gamma mean");
        previous = next;
    }
    return result;
}

} // namespace detail
}} // namespace rabbit_tree::site
