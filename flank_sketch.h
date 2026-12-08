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

    // Position of a key inside the partition of the hash range into `bins`:
    // the bin, and the 16 leading bits of its offset inside that bin. The
    // offset is monotone in the key, so a small table of these 16-bit values
    // rejects most keys before the 64-bit entry of the bin is loaded.
    struct Slot { size_t bin; uint16_t rank; };
    static Slot slot(uint64_t key, size_t bins) {
        const unsigned __int128 product = static_cast<unsigned __int128>(key) * bins;
        return {size_t(product >> 64), uint16_t(uint64_t(product) >> 48)};
    }

    // The window is [left arm][32 middle bases][right arm] on either strand.
    // The three fields roll separately in 64-bit words: no wide shifts.
    template<class Visitor>
    static void visit_windows(const char* seq, size_t length, unsigned arm, uint64_t seed,
                              Visitor&& visit) {
        static const struct Codes {
            uint8_t value[256];
            Codes() {
                for (auto& x : value) x = 4;
                value[uint8_t('A')] = value[uint8_t('a')] = 0; value[uint8_t('C')] = value[uint8_t('c')] = 1;
                value[uint8_t('G')] = value[uint8_t('g')] = 2; value[uint8_t('T')] = value[uint8_t('t')] = 3;
            }
        } codes;
        const unsigned width = 2 * arm + middle_bases;
        const unsigned arm_bits = 2 * arm, top = arm_bits - 2;
        const uint64_t mask = arm_bits == 64 ? ~uint64_t(0) : (uint64_t(1) << arm_bits) - 1;
        uint64_t left = 0, middle = 0, right = 0;       // forward strand
        uint64_t rleft = 0, rmiddle = 0, rright = 0;    // reverse complement
        unsigned valid = 0;
        for (size_t i = 0; i < length; ++i) {
            const uint64_t base = codes.value[uint8_t(seq[i])];
            if (base > 3) { left = middle = right = rleft = rmiddle = rright = 0; valid = 0; continue; }
            left = ((left << 2) | (middle >> 62)) & mask;
            middle = (middle << 2) | (right >> top);
            right = ((right << 2) | base) & mask;
            rright = (rright >> 2) | ((rmiddle & 3) << top);
            rmiddle = (rmiddle >> 2) | ((rleft & 3) << 62);
            rleft = (rleft >> 2) | ((3 - base) << top);
            if (valid < width && ++valid < width) continue;
            const uint64_t plus = (left << arm_bits) | right, minus = (rleft << arm_bits) | rright;
            if (plus == minus) continue;
            const uint64_t key = hash(std::min(plus, minus), seed);
            if (key == UINT64_MAX) continue;
            visit(key, plus < minus ? middle : rmiddle);
        }
    }

    // `ranks` is the 16-bit rejection table of this sketch (see slot()),
    // `repeated` its copy flags; both are scratch owned by the caller.
    void add_contig(const char* seq, size_t length, unsigned arm, uint64_t seed,
                    std::vector<uint8_t>& repeated, std::vector<uint16_t>& ranks) {
        const size_t bins = keys.size();
        uint16_t* const rank = ranks.data();
        visit_windows(seq, length, arm, seed, [&](uint64_t key, uint64_t middle) {
            const Slot at = slot(key, bins);
            if (at.rank > rank[at.bin]) return;
            if (key < keys[at.bin]) {
                keys[at.bin] = key;
                middles[at.bin] = middle;
                repeated[at.bin] = 0;
                rank[at.bin] = at.rank;
            } else if (key == keys[at.bin]) {
                repeated[at.bin] = 1;
            }
        });
    }
    void add_contig(const char* seq, size_t length, unsigned arm, uint64_t seed,
                    std::vector<uint8_t>& repeated) {
        std::vector<uint16_t> ranks(keys.size());
        for (size_t bin = 0; bin < keys.size(); ++bin)
            ranks[bin] = keys[bin] == UINT64_MAX ? UINT16_MAX : slot(keys[bin], keys.size()).rank;
        add_contig(seq, length, arm, seed, repeated, ranks);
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
