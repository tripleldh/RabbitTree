// Long-target Viterbi window filter adapted from HMMER 3.4
// src/impl_sse/vitfilter.c. See LICENSE.txt.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#ifdef __AVX2__
#include <immintrin.h>
#endif
extern "C" {
#include "hmmer.h"
#include "esl_gumbel.h"
#include "esl_sse.h"
}

namespace rabbit_tree {
class ViterbiScan {
    const P7_OPROFILE* om;
#ifdef __AVX2__
    using V = __m256i;
    struct Column { V m, d, i; };
    struct Transitions { V t[7]; };
    struct Word { V v; };
    std::vector<Column> row;
    std::vector<Transitions> transitions;
    std::vector<Word> emissions, dd;

    // One scan object belongs to one profile. The residue and transition
    // scores remain fixed. Read the length-dependent special scores in scan().
    void prepare(int stripes) {
        row.resize(stripes);
        transitions.resize(stripes);
        dd.resize(stripes);
        emissions.resize(stripes * om->abc->Kp);
        const int old = p7O_NQW(om->M);
        auto stripe = [&](const __m128i* src, int step, int q) {
            alignas(32) int16_t a[16];
            for (int lane = 0; lane < 16; ++lane) {
                const int k = lane * stripes + q;
                if (k >= 8 * old) a[lane] = INT16_MIN;
                else std::memcpy(&a[lane], reinterpret_cast<const char*>(src + step * (k % old)) + 2 * (k / old), sizeof(a[lane]));
            }
            return _mm256_load_si256(reinterpret_cast<const V*>(a));
        };
        for (int q = 0; q < stripes; ++q) {
            for (int t = 0; t < 7; ++t) transitions[q].t[t] = stripe(om->twv + t, 7, q);
            dd[q].v = stripe(om->twv + 7 * old, 1, q);
            for (int b = 0; b < om->abc->Kp; ++b) emissions[b * stripes + q].v = stripe(om->rwv[b], 1, q);
        }
    }
    // Shift one word across the 128-bit lane boundary. The first
    // position always gets the saturated negative infinity sentinel.
    static V shift(V x) {
        const auto left = _mm256_permute2x128_si256(_mm256_set1_epi16(INT16_MIN), x, 0x20);
        return _mm256_alignr_epi8(x, left, 14);
    }
    static int peak(V x) {
        return esl_sse_hmax_epi16(_mm_max_epi16(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x, 1)));
    }
#endif
public:
    explicit ViterbiScan(const P7_OPROFILE* model) : om(model) {}

    int scan(const ESL_DSQ* seq, int length, P7_OMX* ox,
             float filter, double probability, P7_HMM_WINDOWLIST* list) {
#ifdef __AVX2__
        const int old = p7O_NQW(om->M);
        if (old <= ox->allocQ8 && (om->mode == p7_LOCAL || om->mode == p7_UNILOCAL)) {
            const int Q = (old + 1) / 2;
            if (row.empty()) prepare(Q);
            list->count = 0;
            ox->M = om->M;
            const float inv = esl_gumbel_invsurv(probability, om->evparam[p7_VMU], om->evparam[p7_VLAMBDA]);
            const int16_t threshold = int(std::ceil((filter + eslCONST_LOG2 * inv + 3.0) * om->scale_w
                - float(om->xw[p7O_E][p7O_MOVE]) - float(om->xw[p7O_C][p7O_MOVE]) + float(om->base_w)));
            const V bottom = _mm256_set1_epi16(INT16_MIN);
            std::fill(row.begin(), row.end(), Column{bottom, bottom, bottom});
            int16_t n = om->base_w, begin = n + om->xw[p7O_N][p7O_MOVE], join = INT16_MIN;
            for (int i = 1; i <= length; ++i) {
                const Word* scores = emissions.data() + seq[i] * Q;
                V match = shift(row.back().m), del = shift(row.back().d), ins = shift(row.back().i);
                V best = bottom, max_del = bottom, carry = bottom;
                const V start = _mm256_set1_epi16(begin);
                for (int q = 0; q < Q; ++q) {
                    const V* t = transitions[q].t;
                    const V a = _mm256_max_epi16(_mm256_adds_epi16(start, t[p7O_BM]), _mm256_adds_epi16(match, t[p7O_MM]));
                    const V b = _mm256_max_epi16(_mm256_adds_epi16(ins, t[p7O_IM]), _mm256_adds_epi16(del, t[p7O_DM]));
                    const V value = _mm256_adds_epi16(_mm256_max_epi16(a, b), scores[q].v);
                    best = _mm256_max_epi16(best, value);
                    match = row[q].m;
                    del = row[q].d;
                    ins = row[q].i;
                    row[q].m = value;
                    row[q].d = carry;
                    row[q].i = _mm256_max_epi16(_mm256_adds_epi16(match, t[p7O_MI]), _mm256_adds_epi16(ins, t[p7O_II]));
                    carry = _mm256_adds_epi16(value, t[p7O_MD]);
                    max_del = _mm256_max_epi16(max_del, carry);
                }
                const int e = peak(best);
                if (e >= threshold) {
                    // Enumerate ties in the original eight-lane stripe order.
                    for (int q = 0; q < old; ++q) for (int k = q; k < om->M; k += old) {
                        int16_t value;
                        std::memcpy(&value, reinterpret_cast<const char*>(&row[k % Q].m) + 2 * (k / Q), sizeof value);
                        if (value == e && !p7_hmmwindow_new(list, 0, i, i - 1, k + 1, 1, 0.0, p7_NOCOMPLEMENT, length)) return eslEMEM;
                    }
                    std::fill(row.begin(), row.end(), Column{bottom, bottom, bottom});
                    continue;
                }
                n += om->xw[p7O_N][p7O_LOOP];
                join = std::max(join + om->xw[p7O_J][p7O_LOOP], e + om->xw[p7O_E][p7O_LOOP]);
                begin = std::max(join + om->xw[p7O_J][p7O_MOVE], n + om->xw[p7O_N][p7O_MOVE]);
                carry = shift(carry);
                if (peak(max_del) + om->ddbound_w <= begin) { row[0].d = carry; continue; }
                // Propagate the first deletion chain and any improvements
                // crossing a stripe boundary. Stop on rejoining a stored row.
                for (int q = 0; q < Q; ++q) {
                    row[q].d = _mm256_max_epi16(row[q].d, carry);
                    carry = _mm256_adds_epi16(row[q].d, dd[q].v);
                }
                int q;
                do {
                    carry = shift(carry);
                    for (q = 0; q < Q; ++q) {
                        if (!_mm256_movemask_epi8(_mm256_cmpgt_epi16(carry, row[q].d))) break;
                        row[q].d = _mm256_max_epi16(row[q].d, carry);
                        carry = _mm256_adds_epi16(row[q].d, dd[q].v);
                    }
                } while (q == Q);
            }
            return eslOK;
        }
#endif
        return p7_ViterbiFilter_longtarget(seq, length, om, ox, filter, probability, list);
    }
};
}
