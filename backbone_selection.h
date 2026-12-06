#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>

namespace rabbit_tree {

// Match the integer SeedSequence and PCG64 stream used by the original
// NumPy selector, including the low/high 32-bit order of permutation draws.
class SelectionRandom {
    using Wide = unsigned __int128;
    Wide state_ = 0, step_;
    uint32_t high_ = 0;
    bool has_high_ = false;

    uint64_t next() {
        constexpr Wide multiplier = (Wide(UINT64_C(0x2360ed051fc65da4)) << 64)
                                  | UINT64_C(0x4385df649fccf645);
        state_ = state_ * multiplier + step_;
        const uint64_t output = uint64_t(state_ >> 64) ^ uint64_t(state_);
        const unsigned rotation = unsigned(state_ >> 122);
        return (output >> rotation) | (output << ((-rotation) & 63));
    }
    uint32_t next32() {
        if (has_high_) { has_high_ = false; return high_; }
        const uint64_t word = next();
        has_high_ = true;
        high_ = uint32_t(word >> 32);
        return uint32_t(word);
    }
public:
    explicit SelectionRandom(Wide seed) {
        uint32_t factor = 0x43b0d7e5U;
        auto hash_word = [&](uint32_t value) {
            value ^= factor;
            factor *= 0x931e8875U;
            value *= factor;
            return value ^ (value >> 16);
        };
        std::array<uint32_t, 4> pool{uint32_t(seed), uint32_t(seed >> 32),
                                     uint32_t(seed >> 64), uint32_t(seed >> 96)};
        for (auto& x : pool) x = hash_word(x);
        for (size_t i = 0; i < pool.size(); ++i)
            for (size_t j = 0; j < pool.size(); ++j) if (i != j) {
                const uint32_t x = 0xca01f9ddU * pool[j] - 0x4973f715U * hash_word(pool[i]);
                pool[j] = x ^ (x >> 16);
            }
        factor = 0x8b51f9ddU;
        std::array<uint64_t, 4> words{};
        for (unsigned i = 0; i < 8; ++i) {
            uint32_t x = pool[i % 4] ^ factor;
            factor *= 0x58f38dedU;
            x *= factor;
            words[i / 2] |= uint64_t(x ^ (x >> 16)) << (32 * (i % 2));
        }
        Wide initial = (Wide(words[0]) << 64) | words[1];
        Wide sequence = (Wide(words[2]) << 64) | words[3];
        step_ = (sequence << 1) | 1;
        next();
        state_ += initial;
        next();
    }
    uint64_t priority() { return next() >> 11; }
    std::vector<uint32_t> permutation(uint32_t n) {
        std::vector<uint32_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        for (uint32_t i = n; i > 1; --i) {
            const uint32_t mask = UINT32_MAX >> __builtin_clz(i - 1);
            uint32_t j;
            do { j = next32() & mask; } while (j >= i);
            std::swap(order[i - 1], order[j]);
        }
        return order;
    }
};

inline std::vector<uint32_t> balanced_backbone(const std::vector<uint32_t>& components,
                                                uint32_t budget, uint64_t seed) {
    const uint32_t n = uint32_t(components.size());
    if (budget == n) {
        std::vector<uint32_t> all(n);
        std::iota(all.begin(), all.end(), 0);
        return all;
    }
    auto order = SelectionRandom(seed).permutation(n);
    const size_t groups = *std::max_element(components.begin(), components.end()) + 1;
    std::vector<std::vector<uint32_t>> members(groups);
    for (auto id : order) members[components[id]].push_back(id);
    SelectionRandom tie_rng(static_cast<unsigned __int128>(seed) + 1000000);
    std::vector<uint64_t> priorities(groups);
    for (auto& value : priorities) value = tie_rng.priority();
    std::vector<uint32_t> active(groups);
    std::iota(active.begin(), active.end(), 0);
    std::stable_sort(active.begin(), active.end(), [&](auto a, auto b) {
        return priorities[a] < priorities[b];
    });
    std::vector<uint32_t> selected;
    selected.reserve(budget);
    for (size_t round = 0; selected.size() < budget; ++round) {
        size_t remaining = 0;
        for (auto group : active) {
            selected.push_back(members[group][round]);
            if (selected.size() == budget) break;
            if (round + 1 < members[group].size()) active[remaining++] = group;
        }
        active.resize(remaining);
    }
    std::sort(selected.begin(), selected.end());
    return selected;
}

}  // namespace rabbit_tree
