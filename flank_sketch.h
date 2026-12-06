#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace rabbit_tree {

// A winning pair of flanks identifies a locus. The intervening DNA is never
// hashed into the key, so a substitution there remains observable.
struct FlankSketch {
    static constexpr unsigned middle_bases = 32;
    std::vector<uint64_t> keys, middles;

    void reset(uint32_t bins) {
        keys.assign(bins, UINT64_MAX);
        middles.resize(bins);
    }

    static uint64_t hash(uint64_t key, uint64_t seed) {
        uint64_t x = key + seed + UINT64_C(0x9e3779b97f4a7c15);
        x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
        return x ^ (x >> 31);
    }

    template<class Visitor>
    static void visit_windows(const char* seq, size_t length, unsigned arm, uint64_t seed,
                              Visitor&& visit) {
        using Wide = unsigned __int128;
        const unsigned width = 2 * arm + middle_bases;
        const unsigned arm_bits = 2 * arm;
        const uint64_t mask = (uint64_t(1) << arm_bits) - 1;
        Wide forward = 0, reverse = 0;
        unsigned valid = 0;
        for (size_t i = 0; i < length; ++i) {
            unsigned base;
            switch (seq[i]) {
                case 'A': case 'a': base = 0; break;
                case 'C': case 'c': base = 1; break;
                case 'G': case 'g': base = 2; break;
                case 'T': case 't': base = 3; break;
                default: forward = reverse = 0; valid = 0; continue;
            }
            forward = (forward << 2) | base;
            reverse = (reverse >> 2) | (Wide(3 - base) << (2 * (width - 1)));
            if (valid < width && ++valid < width) continue;
            auto flanks = [&](Wide window) {
                return ((uint64_t(window >> (arm_bits + 2 * middle_bases)) & mask) << arm_bits)
                     | (uint64_t(window) & mask);
            };
            const uint64_t plus = flanks(forward), minus = flanks(reverse);
            if (plus == minus) continue;
            const uint64_t key = hash(std::min(plus, minus), seed);
            if (key == UINT64_MAX) continue;
            visit(key, uint64_t((plus < minus ? forward : reverse) >> arm_bits));
        }
    }

    void add_contig(const char* seq, size_t length, unsigned arm, uint64_t seed,
                    std::vector<uint8_t>& repeated) {
        visit_windows(seq, length, arm, seed, [&](uint64_t key, uint64_t middle) {
            const size_t bin = size_t((static_cast<unsigned __int128>(key) * keys.size()) >> 64);
            if (key < keys[bin]) {
                keys[bin] = key;
                middles[bin] = middle;
                repeated[bin] = 0;
            } else if (key == keys[bin]) {
                repeated[bin] = 1;
            }
        });
    }

    void finish(const std::vector<uint8_t>& repeated) {
        for (size_t i = 0; i < keys.size(); ++i)
            if (repeated[i]) keys[i] = UINT64_MAX;
    }

    struct Counts { uint64_t shared = 0, differences = 0; };

    Counts compare(const FlankSketch& other) const {
        Counts result;
        for (size_t i = 0; i < keys.size(); ++i) {
            if (keys[i] == UINT64_MAX || keys[i] != other.keys[i]) continue;
            ++result.shared;
            const uint64_t x = middles[i] ^ other.middles[i];
            result.differences += __builtin_popcountll((x | (x >> 1)) & UINT64_C(0x5555555555555555));
        }
        return result;
    }
};

}  // namespace rabbit_tree
