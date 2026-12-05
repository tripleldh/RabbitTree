#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <pybind11/numpy.h>

namespace marker_quartets {
namespace py = pybind11;
using Triple = std::array<double, 3>;
struct Counts {
    Triple weight{}, squared{};
    double pairs(int color) const {
        return std::max(0.0, (weight[color] * weight[color] - squared[color]) / 2);
    }
};

// Components are the three incident clades of a proposed species-tree vertex.
// A resolved gene quartet votes in proportion to the probability that at least
// one edge along its central path survives independent edge contraction.
inline py::array_t<double> scores(const std::vector<int>& leaves, const std::vector<int>& offsets,
        const std::vector<int>& children, const std::vector<double>& weights,
        const std::vector<double>& contract, py::array_t<unsigned char, py::array::c_style> colors,
        int threads) {
    const int nodes = static_cast<int>(leaves.size());
    const int taxa = static_cast<int>(weights.size());
    if (nodes < 1 || threads < 1 || colors.ndim() != 2 || colors.shape(1) != taxa ||
        offsets.size() != leaves.size() + 1 || contract.size() != leaves.size() ||
        offsets.front() != 0 || offsets.back() != static_cast<int>(children.size()) ||
        !std::is_sorted(offsets.begin(), offsets.end()))
        throw std::invalid_argument("Invalid marker tree, weights or tripartition dimensions");
    std::vector<int> parents(nodes, 0), tip_count(taxa, 0);
    for (int n = 0; n < nodes; ++n) {
        const int i = leaves[n];
        if (i < -1 || i >= taxa || (i >= 0) != (offsets[n] == offsets[n+1]) ||
            !std::isfinite(contract[n]) || contract[n] < 0 || contract[n] > 1)
            throw std::invalid_argument("Invalid gene tree node or edge contraction probability");
        if (i >= 0 && ++tip_count[i] != 1)
            throw std::invalid_argument("Duplicate marker tree tip");
        for (int p = offsets[n]; p < offsets[n+1]; ++p) {
            const int child = children[p];
            if (child < 0 || child >= n || ++parents[child] != 1)
                throw std::invalid_argument("Expected a postordered gene tree");
        }
    }
    if (std::find(parents.begin(), parents.end()-1, 0) != parents.end()-1 ||
        std::any_of(weights.begin(), weights.end(), [](double w) { return !std::isfinite(w) || w < 0; }) ||
        std::any_of(colors.data(), colors.data()+colors.size(), [](unsigned char c) { return c > 2; }))
        throw std::invalid_argument("Disconnected tree, invalid weights or invalid tripartition");
    const int patterns = static_cast<int>(colors.shape(0));
    py::array_t<double> result(patterns);
    const auto* color_data = colors.data();
    auto* output = result.mutable_data();
    py::gil_scoped_release release;
    #pragma omp parallel num_threads(threads)
    {
        std::vector<Counts> counts(nodes);
        std::vector<Triple> inside(nodes), outside(nodes);
        #pragma omp for schedule(static)
        for (int pat = 0; pat < patterns; ++pat) {
            const auto* color = color_data + static_cast<size_t>(pat)*taxa;
            for (int n = 0; n < nodes; ++n) {
                Counts& here = counts[n];
                here = {};
                inside[n] = {};
                if (leaves[n] >= 0) {
                    const int i = leaves[n], k = color[i];
                    here.weight[k] = weights[i];
                    here.squared[k] = weights[i]*weights[i];
                    continue;
                }
                for (int pos = offsets[n]; pos < offsets[n+1]; ++pos) {
                    const int child = children[pos];
                    for (int k = 0; k < 3; ++k) {
                        here.weight[k] += counts[child].weight[k];
                        here.squared[k] += counts[child].squared[k];
                        inside[n][k] += inside[child][k];
                    }
                }
                for (int k = 0; k < 3; ++k)
                    inside[n][k] = (1-contract[n])*here.pairs(k) + contract[n]*inside[n][k];
            }
            const Counts& total = counts.back();
            outside.back() = {};
            double score = 0;
            for (int n = nodes-1; n >= 0; --n) {
                if (leaves[n] >= 0) continue;
                auto complement = [&](const Counts& part) {
                    Counts other;
                    for (int k = 0; k < 3; ++k) {
                        other.weight[k] = total.weight[k] - part.weight[k];
                        other.squared[k] = total.squared[k] - part.squared[k];
                    }
                    return other;
                };
                const Counts parent_side = complement(counts[n]);
                Triple all_pairs = outside[n], same_side{};
                auto add_products = [&](const Counts& side) {
                    for (int k = 0; k < 3; ++k)
                        same_side[k] += side.weight[(k+1)%3] * side.weight[(k+2)%3];
                };
                add_products(parent_side);
                for (int pos = offsets[n]; pos < offsets[n+1]; ++pos) {
                    const int child = children[pos];
                    add_products(counts[child]);
                    for (int k = 0; k < 3; ++k) all_pairs[k] += inside[child][k];
                }
                // A same-color pair in this side must meet two differently
                // colored tips arriving from two distinct other directions.
                auto add_vote = [&](const Counts& side, const Triple& supported_pairs) {
                    for (int k = 0; k < 3; ++k) {
                        const int i = (k+1)%3, j = (k+2)%3;
                        const double singles = (total.weight[i]-side.weight[i])*(total.weight[j]-side.weight[j])
                                             - same_side[k] + side.weight[i]*side.weight[j];
                        score += supported_pairs[k]*singles;
                    }
                };
                add_vote(parent_side, outside[n]);
                for (int pos = offsets[n]; pos < offsets[n+1]; ++pos) {
                    const int child = children[pos];
                    add_vote(counts[child], inside[child]);
                    const Counts back = complement(counts[child]);
                    for (int k = 0; k < 3; ++k)
                        outside[child][k] = (1-contract[child])*back.pairs(k)
                                          + contract[child]*(all_pairs[k]-inside[child][k]);
                }
            }
            output[pat] = score;
        }
    }
    return result;
}
}
