#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>
#if defined(__BMI2__) && defined(__x86_64__)
#include <immintrin.h>
#endif

namespace rabbit_tree {

// One low bit per two-bit base whose value differs between members. Rows are
// aligned on the same core loci. Read contiguous blocks of each row.
inline std::vector<uint64_t> variable_base_masks(const std::vector<const std::vector<uint64_t>*>& rows,
                                                  size_t words, int workers) {
    std::vector<uint64_t> masks(words, 0);
    constexpr size_t block = 256;
    #pragma omp parallel for num_threads(workers) schedule(static) if(workers > 1 && words > block)
    for (size_t start = 0; start < words; start += block) {
        const size_t end = std::min(words, start + block);
        const auto& pivot = *rows.front();
        for (size_t i = 1; i < rows.size(); ++i) {
            const auto& row = *rows[i];
            for (size_t w = start; w < end; ++w) masks[w] |= pivot[w] ^ row[w];
        }
        for (size_t w = start; w < end; ++w)
            masks[w] = (masks[w] | (masks[w] >> 1)) & UINT64_C(0x5555555555555555);
    }
    return masks;
}

// Gather both bits of each selected base, in increasing position order.
inline uint64_t gather_core_bases(uint64_t word, uint64_t selected) {
#if defined(__BMI2__) && defined(__x86_64__)
    return _pext_u64(word, selected | (selected << 1));
#else
    if (selected == UINT64_C(0x5555555555555555)) return word;
    uint64_t packed = 0;
    for (unsigned shift = 0; selected; selected &= selected - 1, shift += 2)
        packed |= ((word >> __builtin_ctzll(selected)) & 3) << shift;
    return packed;
#endif
}
} // namespace rabbit_tree
