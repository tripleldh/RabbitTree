#pragma once

// Experimental, cache-only DNA distance kernel. No production default uses it.
// J is the 4x4 joint frequency table on jointly observed A/C/G/T sites:
// d = -(log(det(J)) - (sum(log(row_freq))+sum(log(col_freq)))/2)/4.
// No pseudocount, saturation cap, or missing-distance completion is applied.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace rabbit_tree { namespace paralinear {

using Joint = std::array<uint64_t, 16>;

enum class Status : uint8_t {
    valid = 0, identical, no_overlap, zero_marginal, nonpositive_determinant,
    nonfinite, negative_distance
};

inline const char* status_name(Status status) {
    switch (status) {
    case Status::valid: return "valid";
    case Status::identical: return "identical";
    case Status::no_overlap: return "no_overlap";
    case Status::zero_marginal: return "zero_marginal";
    case Status::nonpositive_determinant: return "nonpositive_determinant";
    case Status::nonfinite: return "nonfinite";
    case Status::negative_distance: return "negative_distance";
    }
    return "unknown";
}

struct Result {
    double distance = std::numeric_limits<double>::quiet_NaN();
    Status status = Status::nonfinite;
    uint64_t overlap = 0;
    bool valid() const { return status == Status::valid || status == Status::identical; }
};

struct Sequence {
    size_t length = 0;
    std::array<std::vector<uint64_t>, 4> planes;
};

inline int base_index(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
    }
}

inline bool valid_missing_symbol(char c) {
    switch (c) {
    case 'R': case 'Y': case 'S': case 'W': case 'K': case 'M':
    case 'B': case 'D': case 'H': case 'V': case 'N':
    case 'r': case 'y': case 's': case 'w': case 'k': case 'm':
    case 'b': case 'd': case 'h': case 'v': case 'n':
    case '-': case '?': case '.': return true;
    default: return false;
    }
}

inline Sequence encode(const std::string& text) {
    Sequence out;
    out.length = text.size();
    for (auto& plane : out.planes) plane.assign((text.size() + 63) / 64, 0);
    for (size_t i = 0; i < text.size(); ++i) {
        const int base = base_index(text[i]);
        if (base >= 0) out.planes[base][i / 64] |= uint64_t(1) << (i % 64);
        else if (!valid_missing_symbol(text[i]))
            throw std::invalid_argument("Non-DNA alignment character: " + std::string(1, text[i]));
    }
    return out;
}

inline Joint joint_counts(const Sequence& a, const Sequence& b) {
    if (a.length != b.length) throw std::invalid_argument("Paralinear alignment lengths differ");
    Joint counts{};
    for (size_t x = 0; x < 4; ++x) for (size_t y = 0; y < 4; ++y) {
        uint64_t count = 0;
        for (size_t w = 0; w < a.planes[x].size(); ++w)
            count += __builtin_popcountll(a.planes[x][w] & b.planes[y][w]);
        counts[4 * x + y] = count;
    }
    return counts;
}

inline Result from_joint(const Joint& counts) {
    Result result;
    std::array<long double, 4> row{}, col{};
    uint64_t changes = 0;
    for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j) {
        const uint64_t count = counts[4 * i + j];
        result.overlap += count;
        row[i] += count;
        col[j] += count;
        if (i != j) changes += count;
    }
    if (!result.overlap) { result.status = Status::no_overlap; return result; }
    // Exact equality of all jointly observed bases is defined as zero, including
    // constant or compositionally unequal sequences with absent nucleotide states.
    if (!changes) {
        result.distance = 0;
        result.status = Status::identical;
        return result;
    }
    for (size_t i = 0; i < 4; ++i) if (row[i] == 0 || col[i] == 0) {
        result.status = Status::zero_marginal;
        return result;
    }
    // Normalize first: det(counts/sqrt(row*col)) equals the normalized
    // determinant in the documented formula. Sample size cancels exactly.
    long double a[4][4];
    for (size_t i = 0; i < 4; ++i) for (size_t j = 0; j < 4; ++j)
        a[i][j] = static_cast<long double>(counts[4 * i + j]) / std::sqrt(row[i] * col[j]);
    int sign = 1;
    long double logdet = 0;
    for (size_t k = 0; k < 4; ++k) {
        size_t pivot = k;
        for (size_t i = k + 1; i < 4; ++i)
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) pivot = i;
        if (a[pivot][k] == 0) {
            result.status = Status::nonpositive_determinant;
            return result;
        }
        if (pivot != k) {
            for (size_t j = 0; j < 4; ++j) std::swap(a[k][j], a[pivot][j]);
            sign = -sign;
        }
        if (a[k][k] < 0) sign = -sign;
        logdet += std::log(std::abs(a[k][k]));
        for (size_t i = k + 1; i < 4; ++i) {
            const long double factor = a[i][k] / a[k][k];
            for (size_t j = k + 1; j < 4; ++j) a[i][j] -= factor * a[k][j];
        }
    }
    if (sign <= 0) { result.status = Status::nonpositive_determinant; return result; }
    result.distance = static_cast<double>(-logdet / 4);
    if (!std::isfinite(result.distance)) result.status = Status::nonfinite;
    else if (result.distance < 0) result.status = Status::negative_distance;
    else result.status = Status::valid;
    return result;
}

inline Result compare(const Sequence& a, const Sequence& b) { return from_joint(joint_counts(a, b)); }

inline std::vector<Result> matrix(const std::vector<Sequence>& sequences, int threads) {
    if (threads < 1) throw std::invalid_argument("Paralinear thread count must be positive");
    const size_t n = sequences.size();
    for (const auto& sequence : sequences)
        if (sequence.length != sequences.front().length)
            throw std::invalid_argument("Paralinear alignment lengths differ");
    std::vector<Result> result(n * n);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            const Result value = compare(sequences[i], sequences[j]);
            result[i * n + j] = value;
            if (i != j) result[j * n + i] = value;
        }
    }
    return result;
}

}} // namespace rabbit_tree::paralinear
