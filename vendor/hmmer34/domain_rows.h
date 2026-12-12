#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <emmintrin.h>

// Only M and I survive a domain row. Reuse the caller's matrix storage:
// rolling MDI row, directory (one vector per block), packed pairs. The
// directory can address a dense worst case without a separate allocation.
namespace {
class DomainRows {
    __m128 *directory, *values;
    int stripes, blocks;
    size_t used = 0;
    static constexpr size_t empty = size_t(-1);
    __m128* key(int i, int b) const { return directory + size_t(i-1)*blocks + b; }
public:
    static constexpr int step = 32;
    DomainRows(__m128* start, int Q, int L)
        : directory(start), values(start + size_t(L)*((Q+step-1)/step)), stripes(Q), blocks((Q+step-1)/step) {}
    __m128* get(int i, int b) const {
        size_t offset;
        std::memcpy(&offset, key(i,b), sizeof(offset));
        return offset == empty ? nullptr : values + offset;
    }
    __m128* reserve(int i, int b, bool live) {
        const size_t pos = live ? used : empty;
        std::memcpy(key(i,b), &pos, sizeof(pos));
        if (!live) return nullptr;
        used += 2 * std::min(step, stripes - b*step);
        return values + pos;
    }
    void save(int i, const __m128* row, const unsigned char* dead) {
        for (int b=0; b<blocks; ++b) {
            auto* x = reserve(i,b,!dead || !dead[b]);
            if (!x) continue;
            const int last = std::min(stripes, (b+1)*step);
            for (int q=b*step; q<last; ++q,x+=2) {
                x[0] = row[3*q+p7X_M];
                x[1] = row[3*q+p7X_I];
            }
        }
    }
    void multiply(int i, const DomainRows& fwd, const __m128* back, const unsigned char* dead) {
        for (int b=0; b<blocks; ++b) {
            auto* x = fwd.get(i,b);
            auto* y = reserve(i,b,x && (!dead || !dead[b]));
            if (!y) continue;
            const int last = std::min(stripes, (b+1)*step);
            __m128 any = _mm_setzero_ps();
            for (int q=b*step; q<last; ++q,x+=2,y+=2) {
                y[0] = _mm_mul_ps(x[0],back[3*q+p7X_M]);
                y[1] = _mm_mul_ps(x[1],back[3*q+p7X_I]);
                any = _mm_or_ps(any,_mm_or_ps(y[0],y[1]));
            }
            // Forward and Backward can both be live yet have disjoint
            // support. Reuse that space when every product is bitwise +0.
            if (_mm_movemask_epi8(_mm_cmpeq_epi32(_mm_castps_si128(any),_mm_setzero_si128())) == 0xffff) {
                used -= 2 * (last - b*step);
                reserve(i,b,false);
            }
        }
    }
    float posterior(int i, int k, bool insert) const {
        const int q = (k-1) % stripes;
        const auto* row = get(i, q/step);
        if (!row) return 0;
        float v[4];
        _mm_storeu_ps(v, row[2*(q%step) + insert]);
        return v[(k-1)/stripes];
    }
};
}
