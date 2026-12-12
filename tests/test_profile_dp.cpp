// Compare every live DP cell against the unmodified HMMER 3.4 static library.
#include "vendor/hmmer34/seed_scan.h"
#include "vendor/hmmer34/viterbi_scan.h"
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <emmintrin.h>
extern "C" {
#include "hmmer.h"
int rt_Forward(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, float*);
int rt_ForwardParser(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, float*);
int rt_Backward(const ESL_DSQ*, int, const P7_OPROFILE*, const P7_OMX*, P7_OMX*, float*);
int rt_BackwardParser(const ESL_DSQ*, int, const P7_OPROFILE*, const P7_OMX*, P7_OMX*, float*);
int rt_domain_alignment(const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_posterior_status(const P7_OPROFILE*, const P7_OMX*, const P7_OMX*, const P7_OMX*);
int rt_domain_grow(P7_OMX*, int, int, int);
int rt_domain_forward(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, float*);
int rt_domain_backward(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_compact_alignment(const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_trace(const P7_OPROFILE*, P7_OMX*, P7_OMX*, P7_TRACE*);
int rt_domain_samples(P7_DOMAINDEF*, const P7_OPROFILE*, const P7_OMX*, int, int);
}

template<auto Destroy, class T> static auto own(T* object) {
    if (!object) throw std::bad_alloc();
    return std::unique_ptr<T, decltype(Destroy)>(object, Destroy);
}

static void ok(int status) {
    if (status != eslOK) throw std::runtime_error("Unexpected HMMER status " + std::to_string(status));
}

static void compare(const P7_OMX& ref, const P7_OMX& test, bool parser, float a, float b, const char* stage) {
    if (std::memcmp(&a, &b, sizeof a) || ref.M != test.M || ref.L != test.L)
        throw std::runtime_error(std::string(stage) + " score/size, M=" + std::to_string(ref.M));
    const size_t bytes = sizeof(__m128) * 3 * p7O_NQF(ref.M);
    for (int i = 0; i <= ref.L; ++i) {
        if ((!parser || i == 0) && std::memcmp(ref.dpf[i], test.dpf[i], bytes))
            throw std::runtime_error(std::string(stage) + " states, M=" + std::to_string(ref.M) + " row=" + std::to_string(i));
        if (std::memcmp(&ref.xmx[i*p7X_NXCELLS], &test.xmx[i*p7X_NXCELLS], p7X_NXCELLS * sizeof(float)))
            throw std::runtime_error(std::string(stage) + " specials at row " + std::to_string(i));
    }
}

// Compare every sampled domain before clustering, including RNG consumption.
static void check_samples(const P7_OPROFILE* om, const ESL_DSQ* seq, const P7_OMX* fwd) {
    auto reference = own<esl_randomness_Destroy>(esl_randomness_Create(123));
    auto rng = own<esl_randomness_Destroy>(esl_randomness_Create(123));
    auto ddef = own<p7_domaindef_Destroy>(p7_domaindef_Create(rng.get()));
    auto trace = own<p7_trace_Destroy>(p7_trace_Create());
    const int first = 37;
    ok(rt_domain_samples(ddef.get(), om, fwd, first, fwd->L));
    int count = 0;
    for (int t = 0; t < ddef->nsamples; ++t) {
        ok(p7_StochasticTrace(reference.get(), seq, fwd->L, om, fwd, trace.get()));
        ok(p7_trace_Index(trace.get()));
        for (int j = 0; j < trace->ndom; ++j) {
            if (count >= ddef->sp->n) throw std::runtime_error("Missing sampled domain");
            const auto& d = ddef->sp->sp[count++];
            if (d.idx != t || d.i != first - 1 + trace->sqfrom[j] || d.j != first - 1 + trace->sqto[j] ||
                d.k != trace->hmmfrom[j] || d.m != trace->hmmto[j])
                throw std::runtime_error("Sampled domain mismatch");
        }
        ok(p7_trace_Reuse(trace.get()));
    }
    if (count != ddef->sp->n || esl_random(reference.get()) != esl_random(rng.get()))
        throw std::runtime_error("Unexpected domain count or random stream");
}

static void run(ESL_RANDOMNESS* rng, const ESL_ALPHABET* abc, const P7_BG* bg, int width, int length, bool long_deletions, bool matched = false) {
    P7_OPROFILE* profile = nullptr;
    ok(p7_oprofile_Sample(rng, abc, bg, width, length, nullptr, nullptr, &profile));
    auto om = own<p7_oprofile_Destroy>(profile);
    const int stripes = p7O_NQF(width);
    if (long_deletions) {
        // Carries survive multiple segment boundaries; zero transitions also
        // force the OA masks to differ between lanes in the middle of a stripe.
        for (int q = 0; q < stripes; ++q)
            om->tfv[7*stripes+q] = _mm_set_ps(0.999f, q%17 ? 0.997f : 0.f, 0.993f, 0.995f);
    }
    std::vector<ESL_DSQ> seq(length + 2, eslDSQ_SENTINEL);
    for (int i = 1; i <= length; ++i) seq[i] = esl_rnd_Roll(rng, abc->K);
    // A long single-domain match drives B and E to zero after rescaling.
    // This exercises empty DP blocks with and without flush-to-zero.
    if (matched) {
        ok(p7_oprofile_ReconfigUnihit(om.get(), length));
        auto probability = [](__m128& transition, float value) {
            // Keep boundary and impossible transitions at their original zero.
            transition = _mm_and_ps(_mm_cmpgt_ps(transition, _mm_setzero_ps()), _mm_set1_ps(value));
        };
        for (int q = 0; q < stripes; ++q) {
            for (int t : {p7O_MM, p7O_IM, p7O_DM}) probability(om->tfv[7*q+t], .99f);
            for (int t : {p7O_MI, p7O_MD}) probability(om->tfv[7*q+t], .005f);
            probability(om->tfv[7*q+p7O_II], .01f);
            probability(om->tfv[7*stripes+q], .01f);
        }
        for (int k = 0; k < width; ++k) {
            for (int x = 0; x < abc->K; ++x) {
                float lane[4];
                auto& emission = om->rfv[x][k % stripes];
                _mm_storeu_ps(lane, emission);
                lane[k / stripes] = x == seq[k+1] ? 3.99f : 0.001f;
                emission = _mm_loadu_ps(lane);
            }
        }
    }
    for (bool parser : {false, true}) {
        auto matrix = [&] {
            auto m = own<p7_omx_Destroy>(p7_omx_Create(width, parser ? 0 : length, length));
            // The release Backward kernel leaves M/I/D at row zero untouched.
            std::memset(m->dpf[0], 0, 3 * stripes * sizeof(__m128));
            std::memset(m->xmx, 0, (length+1)*p7X_NXCELLS*sizeof(float));
            return m;
        };
        auto f = matrix(), g = matrix(), b = matrix(), c = matrix();
        float s1, s2;
        ok((parser ? p7_ForwardParser : p7_Forward)(seq.data(), length, om.get(), f.get(), &s1));
        ok((parser ? rt_ForwardParser : rt_Forward)(seq.data(), length, om.get(), g.get(), &s2));
        compare(*f, *g, parser, s1, s2, "forward");
        if (!parser) check_samples(om.get(), seq.data(), f.get());
        if (matched && !parser) {
            bool sparse_row = false;
            for (int i = 1; i <= length; ++i) if (f->xmx[i*p7X_NXCELLS+p7X_B] == 0.f) {
                for (int q = 0; q+32 <= stripes; q += 32) {
                    __m128i bits = _mm_setzero_si128();
                    for (int j = 3*q; j < 3*(q+32); ++j)
                        bits = _mm_or_si128(bits, _mm_castps_si128(f->dpf[i][j]));
                    if (_mm_movemask_epi8(_mm_cmpeq_epi8(bits, _mm_setzero_si128())) == 0xffff) sparse_row = true;
                }
            }
            if (!sparse_row) throw std::runtime_error("Sparse DP fixture did not exercise an empty block");
        }
        if (f->has_own_scales != g->has_own_scales || std::memcmp(&f->totscale, &g->totscale, sizeof(float)))
            throw std::runtime_error("Forward scaling mismatch");
        ok((parser ? p7_BackwardParser : p7_Backward)(seq.data(), length, om.get(), f.get(), b.get(), &s1));
        ok((parser ? rt_BackwardParser : rt_Backward)(seq.data(), length, om.get(), g.get(), c.get(), &s2));
        compare(*b, *c, parser, s1, s2, "backward");
        if (b->has_own_scales != c->has_own_scales || std::memcmp(&b->totscale, &c->totscale, sizeof(float)))
            throw std::runtime_error("Backward scaling mismatch");
        if (!parser) {
            auto compact = own<p7_omx_Destroy>(p7_omx_Create(width, 0, 0));
            auto products = matrix();
            ok(rt_domain_grow(compact.get(), width, length, length));
            ok(rt_domain_forward(seq.data(), length, om.get(), products.get(), nullptr));
            float backward;
            ok(rt_domain_backward(seq.data(), length, om.get(), products.get(), compact.get(), &backward));
            if (std::memcmp(&backward, &s1, sizeof s1)) throw std::runtime_error("Rolling domain score mismatch");
            // Exercise independent row scaling, including the shared error path.
            if (long_deletions) {
                compact->has_own_scales = b->has_own_scales = c->has_own_scales = true;
                for (int i = 1; i <= length; ++i) {
                    const size_t j = size_t(i)*p7X_NXCELLS + p7X_SCALE;
                    compact->xmx[j] = b->xmx[j] = c->xmx[j] = f->xmx[j] * (i % 2 ? 1.125f : 0.875f);
                }
                auto scratch = matrix();
                const float saved = b->xmx[p7X_N];
                b->xmx[p7X_N] = c->xmx[p7X_N] = 0;
                if (p7_Decoding(om.get(), f.get(), b.get(), scratch.get()) != eslERANGE ||
                    rt_domain_posterior_status(om.get(), g.get(), c.get(), c.get()) != eslERANGE)
                    throw std::runtime_error("Domain overflow mismatch");
                b->xmx[p7X_N] = c->xmx[p7X_N] = saved;
            }
            ok(p7_Decoding(om.get(), f.get(), b.get(), b.get()));
            ok(p7_OptimalAccuracy(om.get(), b.get(), f.get(), &s1));
            ok(rt_domain_posterior_status(om.get(), g.get(), c.get(), c.get()));
            ok(rt_domain_alignment(om.get(), c.get(), g.get(), &s2));
            compare(*b, *c, false, 0, 0, "posterior");
            compare(*f, *g, false, s1, s2, "optimal accuracy");
            ok(rt_domain_compact_alignment(om.get(), compact.get(), products.get(), &s2));
            compare(*f, *products, false, s1, s2, "compact optimal accuracy");
            auto reference = own<p7_trace_Destroy>(p7_trace_CreateWithPP());
            auto packed = own<p7_trace_Destroy>(p7_trace_CreateWithPP());
            ok(p7_OATrace(om.get(), b.get(), f.get(), reference.get()));
            ok(rt_domain_trace(om.get(), compact.get(), products.get(), packed.get()));
            const size_t n = reference->N;
            if (n != size_t(packed->N) || std::memcmp(reference->st, packed->st, n) ||
                std::memcmp(reference->i, packed->i, n*sizeof(int)) || std::memcmp(reference->k, packed->k, n*sizeof(int)) ||
                std::memcmp(reference->pp, packed->pp, n*sizeof(float))) throw std::runtime_error("Compact traceback mismatch");

            // Bias correction reuses the traceback workspace for a score only.
            ok(p7_Forward(seq.data(), length, om.get(), f.get(), &s1));
            ok(rt_ForwardParser(seq.data(), length, om.get(), g.get(), &s2));
            if (std::memcmp(&s1, &s2, sizeof s1))
                throw std::runtime_error("Bias-correction Forward score mismatch");
        }
    }
}

// Compare the seed windows before extension/merging can hide a disagreement.
// Exercise incomplete vectors, four-row tails, ambiguous symbols, repeated
// threshold crossings and scanner reuse across targets of different lengths.
static void check_seeds(ESL_RANDOMNESS* rng, const ESL_ALPHABET* abc, P7_BG* bg) {
    int hits = 0;
    for (int width : {31,32,33,63,64,65,97,255,1025}) {
        P7_OPROFILE* profile = nullptr;
        ok(p7_oprofile_Sample(rng, abc, bg, width, 100, nullptr, nullptr, &profile));
        auto model = own<p7_oprofile_Destroy>(profile);
        auto data = own<p7_hmm_ScoreDataDestroy>(p7_hmm_ScoreDataCreate(model.get(),nullptr));
        auto ox = own<p7_omx_Destroy>(p7_omx_Create(width,0,width));
        profile->max_length = width;
        profile->evparam[p7_MLAMBDA] = 0.7f;
        profile->evparam[p7_MMU] = -5.f;
        std::vector<ESL_DSQ> seq(width*2+9, eslDSQ_SENTINEL);
        for (int j=1; j<=2*width+7; ++j)
            seq[j] = (j%19==0 ? abc->Kp-3 : esl_rnd_Roll(rng,abc->K));
        for (int j=1; j<=width; ++j) {
            const auto* row = data->ssv_scores+j*abc->Kp;
            seq[j+3] = std::min_element(row,row+abc->K)-row;
        }
        rabbit_tree::SeedScan scanner;
        for (int n : {1,2,3,4,5,2*width+7,width,width-1,width-2,width-3}) {
            P7_HMM_WINDOWLIST ref{}, trial{};
            ok(p7_hmmwindow_init(&ref));
            ok(p7_hmmwindow_init(&trial));
            ok(p7_SSVFilter_longtarget(seq.data(),n,profile,ox.get(),data.get(),bg,0.02,&ref));
            ok(scanner.scan(seq.data(),n,profile,ox.get(),data.get(),bg,0.02,&trial));
            if (ref.count != trial.count) throw std::runtime_error("Seed count mismatch");
            hits += ref.count;
            for (int i=0; i<ref.count; ++i) {
                const auto& a = ref.windows[i]; const auto& b = trial.windows[i];
                if (a.n!=b.n || a.k!=b.k || a.length!=b.length || a.score!=b.score ||
                    a.target_len!=b.target_len || a.complementarity!=b.complementarity)
                    throw std::runtime_error("Seed window or score mismatch");
            }
            std::free(ref.windows);
            std::free(trial.windows);
        }
    }
    if (!hits) throw std::runtime_error("Seed test did not exercise extension");
}

// Check the unmerged Viterbi window stream, including the order of ties.
// Reconfigure the same profile repeatedly, as in a multi-window batch.
static void check_viterbi(ESL_RANDOMNESS* rng, const ESL_ALPHABET* abc, P7_BG* bg) {
    int hits = 0, ties = 0, empty = 0;
    for (int width : {7, 15, 16, 17, 23, 24, 25, 31, 32, 33, 48, 65, 127, 256, 513, 1025, 3728}) {
        P7_OPROFILE* profile = nullptr;
        ok(p7_oprofile_Sample(rng, abc, bg, width, 100, nullptr, nullptr, &profile));
        auto model = own<p7_oprofile_Destroy>(profile);
        auto ox = own<p7_omx_Destroy>(p7_omx_Create(width, 0, width));
        profile->evparam[p7_VLAMBDA] = 0.7f;
        profile->evparam[p7_VMU] = -5.f;
        std::vector<ESL_DSQ> seq(2 * width + 3, eslDSQ_SENTINEL);
        for (size_t i = 1; i + 1 < seq.size(); ++i)
            seq[i] = i % 19 == 0 ? abc->Kp - 3 : esl_rnd_Roll(rng, abc->K);
        auto compare_windows = [&](rabbit_tree::ViterbiScan& scan, int n, float filter) {
            ok(p7_oprofile_ReconfigRestLength(profile, n));
            P7_HMM_WINDOWLIST a{}, b{};
            ok(p7_hmmwindow_init(&a));
            ok(p7_hmmwindow_init(&b));
            ok(p7_ViterbiFilter_longtarget(seq.data(), n, profile, ox.get(), filter, 0.003, &a));
            ok(scan.scan(seq.data(), n, ox.get(), filter, 0.003, &b));
            if (a.count != b.count) throw std::runtime_error("Viterbi hit count mismatch");
            hits += a.count;
            empty += !a.count;
            for (int i = 0; i < a.count; ++i) {
                const auto& x = a.windows[i];
                const auto& y = b.windows[i];
                ties += i && x.n == a.windows[i - 1].n;
                if (x.n != y.n || x.k != y.k || x.fm_n != y.fm_n || x.score != y.score ||
                    x.id != y.id || x.length != y.length || x.target_len != y.target_len ||
                    x.complementarity != y.complementarity)
                    throw std::runtime_error("Viterbi window or tie order mismatch");
            }
            std::free(a.windows);
            std::free(b.windows);
        };
        rabbit_tree::ViterbiScan scan(profile);
        for (int n : {1, width - 1, width, 2 * width + 1})
            for (float filter : {-19.f, -10.f, -6.f, 0.f, 10.f})
                compare_windows(scan, n, filter);
        // Force long deletion propagation and tied maxima across SIMD lanes.
        const int stripes = p7O_NQW(width);
        for (int q = 0; q < stripes; ++q) {
            profile->twv[7 * stripes + q] = _mm_setzero_si128();
            profile->twv[7 * q + p7O_BM] = _mm_setzero_si128();
            for (int b = 0; b < abc->Kp; ++b) profile->rwv[b][q] = _mm_setzero_si128();
        }
        profile->ddbound_w = INT16_MAX;
        rabbit_tree::ViterbiScan tied(profile);
        compare_windows(tied, 3, -20.f);
        compare_windows(tied, width, 10.f);
    }
    if (!hits || !ties || !empty) throw std::runtime_error("Incomplete Viterbi coverage");
}

int main() {
    auto rng = own<esl_randomness_Destroy>(esl_randomness_Create(42));
    auto abc = own<esl_alphabet_Destroy>(esl_alphabet_Create(eslDNA));
    auto bg = own<p7_bg_Destroy>(p7_bg_Create(abc.get()));
    for (bool flush : {false, true}) {
        _MM_SET_FLUSH_ZERO_MODE(flush ? _MM_FLUSH_ZERO_ON : _MM_FLUSH_ZERO_OFF);
        for (int width : {4, 9, 99, 100, 507, 509, 512, 513, 544, 1023, 3728}) {
            for (bool long_deletions : {false, true}) run(rng.get(), abc.get(), bg.get(), width, 63, long_deletions);
        }
        run(rng.get(), abc.get(), bg.get(), 768, 800, false, true);
        for (int length : {1, 2}) run(rng.get(), abc.get(), bg.get(), 9, length, false);
    }
    check_seeds(rng.get(),abc.get(),bg.get());
    check_viterbi(rng.get(),abc.get(),bg.get());
    std::cout << "Seed scans, Viterbi windows, Forward/Backward, sampled domains, OA and compact traceback match HMMER bit for bit\n";
}
