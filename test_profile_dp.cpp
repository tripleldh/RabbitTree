// Compare every live DP cell against the unmodified HMMER 3.4 static library.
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

static void run(ESL_RANDOMNESS* rng, const ESL_ALPHABET* abc, const P7_BG* bg, int width, int length, bool long_deletions) {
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
        if (f->has_own_scales != g->has_own_scales || std::memcmp(&f->totscale, &g->totscale, sizeof(float)))
            throw std::runtime_error("Forward scaling mismatch");
        ok((parser ? p7_BackwardParser : p7_Backward)(seq.data(), length, om.get(), f.get(), b.get(), &s1));
        ok((parser ? rt_BackwardParser : rt_Backward)(seq.data(), length, om.get(), g.get(), c.get(), &s2));
        compare(*b, *c, parser, s1, s2, "backward");
        if (b->has_own_scales != c->has_own_scales || std::memcmp(&b->totscale, &c->totscale, sizeof(float)))
            throw std::runtime_error("Backward scaling mismatch");
        if (!parser) {
            // Exercise independent row scaling, including the shared error path.
            if (long_deletions) {
                b->has_own_scales = c->has_own_scales = true;
                for (int i = 1; i <= length; ++i) {
                    const size_t j = size_t(i)*p7X_NXCELLS + p7X_SCALE;
                    b->xmx[j] = c->xmx[j] = f->xmx[j] * (i % 2 ? 1.125f : 0.875f);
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
        }
    }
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
    }
    std::cout << "44 profiles: forward/backward, full/parser and optimal-accuracy matrices match HMMER bit for bit\n";
}
