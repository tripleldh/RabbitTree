// Long-target ungapped seed filter. Threshold, tie order, extension and
// windows follow HMMER 3.4 impl_sse/msvfilter.c (see LICENSE.txt).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#ifdef __AVX2__
#include <immintrin.h>
#endif
extern "C" {
#include "hmmer.h"
#include "esl_gumbel.h"
}

namespace rabbit_tree {
class SeedScan {
#ifdef __AVX2__
    int stride = 0;
    std::vector<int8_t> emissions, rows;

    // Store scores relative to the restart score, biased by -128. Signed
    // saturation implements max(restart, score + emission) in one instruction.
    // Follow four diagonals in time before storing the next DP row. If a hit
    // occurs, replay from the untouched input row to find the first hit.
    template<int Steps>
    inline bool advance(const ESL_DSQ* seq, int width, const int8_t* prev, int8_t* next, int cutoff) const {
        const int8_t* delta[Steps];
        for (int t = 0; t < Steps; ++t)
            delta[t] = emissions.data() + int(seq[t]) * stride + 32 + t + 1 - Steps;
        __m256i peak = _mm256_set1_epi8(-128);
        // Include the last position even on the first of the Steps rows.
        for (int j = 1; j <= width + Steps - 1; j += 32) {
            __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev + j - Steps));
            for (int t = 0; t < Steps; ++t) {
                x = _mm256_adds_epi8(x, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(delta[t] + j)));
                peak = _mm256_max_epi8(peak, x);
            }
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(next + j), x);
        }
        return _mm256_movemask_epi8(_mm256_cmpgt_epi8(peak, _mm256_set1_epi8(cutoff - 1))) != 0;
    }

    static int emit(const ESL_DSQ* seq, int length, int i, const int8_t* row, int base, const P7_OPROFILE* om,
                    const P7_SCOREDATA* data, P7_HMM_WINDOWLIST* list) {
        // Equal scores must resolve in HMMER's stripe/lane order.
        const int stripes = p7O_NQB(om->M);
        int end = 0, best = base;
        for (int q = 1; q <= stripes; ++q)
            for (int k = q; k <= om->M; k += stripes) {
                const int score = row[k] + 128 + base;
                if (score > best) { best = score; end = k; }
            }
        auto delta = [&](int k, int n) { return om->bias_b - data->ssv_scores[k * om->abc->Kp + seq[n]]; };
        int start = end, pos = i;
        for (int rem = best; rem > base; --start, --pos) rem -= delta(start, pos);
        ++start;
        ++pos;
        int last = i, score = best;
        for (int k = end + 1, n = i + 1; k < om->M && n <= length; ++k, ++n) {
            score += delta(k, n);
            if (score >= best) { best = score; last = n; }
            else if (n - last == 5) break;
        }
        end += last - i;
        const float bits = (float(best - om->tjb_b) - float(om->base_b)) / om->scale_b - 3.0f;
        if (!p7_hmmwindow_new(list, 0, pos, 0, end, end - start + 1, bits, p7_NOCOMPLEMENT, length)) return -1;
        return last;
    }
#endif
public:
    // One scanner per profile. Non-AVX2 builds and unusual score ranges
    // keep the unmodified library path.
    int scan(const ESL_DSQ* seq, int length, P7_OPROFILE* om, P7_OMX* ox, const P7_SCOREDATA* data,
             P7_BG* bg, double P, P7_HMM_WINDOWLIST* list) {
#ifdef __AVX2__
        const float invP = esl_gumbel_invsurv(P, om->evparam[p7_MMU], om->evparam[p7_MLAMBDA]);
        float nullsc;
        p7_bg_SetLength(bg, om->max_length);
        p7_oprofile_ReconfigMSVLength(om, om->max_length);
        p7_bg_NullOne(bg, seq, om->max_length, &nullsc);
        const int threshold = int(std::ceil((nullsc + invP * eslCONST_LOG2 + 3.0) * om->scale_b +
                                            om->base_b + om->tec_b + om->tjb_b));
        const int base = int(om->base_b) - om->tjb_b - om->tbm_b;
        // Before a hit the previous score is at most threshold-1. Neither
        // unsigned addition overflow nor clamping a penalty to -128 may
        // affect any such path.
        if (base >= 0 && threshold > base && threshold - base <= 129 && om->bias_b <= 127 &&
            threshold <= 255 && threshold + om->bias_b <= 256 && p7O_NQB(om->M) <= ox->allocQ16) {
            if (!stride) {
                stride = om->M + 96;
                rows.assign(2 * stride, -128);
                emissions.assign(om->abc->Kp * stride, -128);
                for (int b = 0; b < om->abc->Kp; ++b) {
                    int8_t* row = emissions.data() + b * stride + 32;
                    for (int k = 1; k <= om->M; ++k)
                        row[k] = std::max(-128, om->bias_b - data->ssv_scores[k * om->abc->Kp + b]);
                }
            }
            ox->M = om->M;
            int8_t* prev = rows.data() + 32;
            int8_t* next = prev + stride;
            std::fill_n(prev + 1, om->M, int8_t(-128));
            const int cutoff = threshold - base - 128;
            for (int i = 1; i <= length;) {
                if (length - i >= 3 && !advance<4>(seq + i, om->M, prev, next, cutoff)) {
                    std::swap(prev, next);
                    i += 4;
                } else if (!advance<1>(seq + i, om->M, prev, next, cutoff)) {
                    std::swap(prev, next);
                    ++i;
                } else {
                    const int last = emit(seq, length, i, next, base, om, data, list);
                    if (last < 0) return eslEMEM;
                    std::fill_n(prev + 1, om->M, int8_t(-128));
                    i = last + 1;
                }
            }
            return eslOK;
        }
#endif
        return p7_SSVFilter_longtarget(seq, length, om, ox, data, bg, P, list);
    }
};
} // namespace rabbit_tree
