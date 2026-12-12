// Long-target domain sampling, adapted from HMMER 3.4 impl_sse/stotrace.c
// and Easel esl_rnd_FChoose (see LICENSE.txt and easel/LICENSE.txt).
// Only the endpoints of each sampled domain survive into clustering.
#include <memory>
#include <new>
#include <emmintrin.h>
extern "C" {
#include "hmmer.h"
#include "esl_vectorops.h"
}

namespace {
struct Match {
    int k;
    double b, m, ins;
};
struct Segment {
    int from, to, first, last;
};

inline float lane(__m128 v, int r) {
    float a[4];
    _mm_storeu_ps(a, v);
    return a[r];
}

// The most recent M(i,k) for each row recurs across many paths. Cache
// only its probability cutoffs, never a sample or a random number.
inline int predecessor(ESL_RANDOMNESS* rng, const P7_OPROFILE* om, const P7_OMX* fwd, int i, int k, Match& cut) {
    if (cut.k != k) {
        const int Q = p7O_NQF(om->M);
        const int q = (k - 1) % Q, r = (k - 1) / Q;
        const auto* t = om->tfv + 7 * q;
        const auto* diagonal = fwd->dpf[i - 1] + 3 * (q ? q - 1 : Q - 1);
        const auto prev = [&](int state) { return k == 1 ? 0.f : lane(diagonal[state], r - (q == 0)); };
        float p[] = {fwd->xmx[(i - 1) * p7X_NXCELLS + p7X_B] * lane(t[p7O_BM], r), prev(p7X_M) * lane(t[p7O_MM], r),
                     prev(p7X_I) * lane(t[p7O_IM], r), prev(p7X_D) * lane(t[p7O_DM], r)};
        // Preserve Easel's float normalization followed by double FChoose.
        esl_vec_FNorm(p, 4);
        const double b = p[0], m = b + p[1], ins = m + p[2], sum = ins + p[3];
        cut = {k, b / sum, m / sum, ins / sum};
    }
    const double u = esl_random(rng);
    return u < cut.b ? p7T_B : u < cut.m ? p7T_M : u < cut.ins ? p7T_I : p7T_D;
}
inline int choose(ESL_RANDOMNESS* rng, float p, float q, int a, int b) {
    float mass[] = {p, q};
    esl_vec_FNorm(mass, 2);
    return esl_rnd_FChoose(rng, mass, 2) ? b : a;
}
inline int end_state(ESL_RANDOMNESS* rng, const P7_OMX* fwd, int i, int& k) {
    const int Q = p7O_NQF(fwd->M);
    const double u = esl_random(rng);
    const __m128 norm = _mm_set1_ps(1.0 / fwd->xmx[i * p7X_NXCELLS + p7X_E]);
    double sum = 0;
    // As in stotrace, the scaled masses can sum to slightly less than one.
    for (;;) {
        const double before = sum;
        for (int q = 0; q < Q; ++q)
            for (int state : {p7X_M, p7X_D}) {
                const auto mass = _mm_mul_ps(fwd->dpf[i][3 * q + state], norm);
                for (int r = 0; r < 4; ++r) {
                    sum += lane(mass, r);
                    if (u < sum) {
                        k = r * Q + q + 1;
                        return state == p7X_M ? p7T_M : p7T_D;
                    }
                }
            }
        if (!(sum > before)) return -1;
    }
}
} // namespace

extern "C" int rt_domain_samples(P7_DOMAINDEF* ddef, const P7_OPROFILE* om, const P7_OMX* fwd, int first,
                                 int length) {
    if (length <= 0 || length != fwd->L || om->M != fwd->M) return eslEINVAL;
    std::unique_ptr<Match[]> cache(new (std::nothrow) Match[size_t(length) + 1]());
    std::unique_ptr<Segment[]> domains(new (std::nothrow) Segment[length]);
    if (!cache || !domains) return eslEMEM;
    const int Q = p7O_NQF(om->M);
    auto* rng = ddef->r;
    for (int t = 0; t < ddef->nsamples; ++t) {
        int n = 0, i = length, k = 0, state = p7T_C;
        // N has no more random choices and contributes no coordinates.
        while (state != p7T_N) {
            if (!i && state != p7T_B) return eslEINVAL;
            const float* x = fwd->xmx + size_t(i) * p7X_NXCELLS;
            if (state == p7T_M) {
                if (k < 1 || k > om->M) return eslEINVAL;
                auto& block = domains[n - 1];
                if (!block.last) {
                    block.last = k;
                    block.to = i;
                }
                block.first = k;
                block.from = i;
                state = predecessor(rng, om, fwd, i, k, cache[i]);
                --i;
                --k;
            } else if (state == p7T_D) {
                if (k < 2) return eslEINVAL;
                const int q = (k - 2) % Q, r = (k - 2) / Q;
                const auto* row = fwd->dpf[i] + 3 * q;
                state = choose(rng, lane(row[p7X_M], r) * lane(om->tfv[7 * q + p7O_MD], r),
                               lane(row[p7X_D], r) * lane(om->tfv[7 * Q + q], r), p7T_M, p7T_D);
                --k;
            } else if (state == p7T_I) {
                if (k < 1 || k > om->M) return eslEINVAL;
                const int q = (k - 1) % Q, r = (k - 1) / Q;
                const auto* row = fwd->dpf[i - 1] + 3 * q;
                state = choose(rng, lane(row[p7X_M], r) * lane(om->tfv[7 * q + p7O_MI], r),
                               lane(row[p7X_I], r) * lane(om->tfv[7 * q + p7O_II], r), p7T_M, p7T_I);
                --i;
            } else if (state == p7T_C || state == p7T_J) {
                const bool c = state == p7T_C;
                const float* prev = x - p7X_NXCELLS;
                const int next =
                    choose(rng, prev[c ? p7X_C : p7X_J] * om->xf[c ? p7O_C : p7O_J][p7O_LOOP],
                           x[p7X_E] * om->xf[p7O_E][c ? p7O_MOVE : p7O_LOOP] * x[p7X_SCALE], state, p7T_E);
                if (next == state) --i;
                state = next;
            } else if (state == p7T_E) {
                if (n == length) return eslEINVAL;
                domains[n++] = {};
                state = end_state(rng, fwd, i, k);
            } else if (state == p7T_B) {
                state =
                    choose(rng, x[p7X_N] * om->xf[p7O_N][p7O_MOVE], x[p7X_J] * om->xf[p7O_J][p7O_MOVE], p7T_N, p7T_J);
            } else
                return eslEINVAL;
        }
        // Traceback walks backwards. Clustering expects forward order.
        while (n) {
            const auto& d = domains[--n];
            const int status = p7_spensemble_Add(ddef->sp, t, d.from + first - 1, d.to + first - 1, d.first, d.last);
            if (status != eslOK) return status;
        }
    }
    return eslOK;
}
