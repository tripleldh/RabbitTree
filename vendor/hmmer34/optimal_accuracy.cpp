// Domain posterior decoding and optimal-accuracy DP fill, adapted from
// HMMER 3.4 src/impl_sse/decoding.c and optacc.c (S. Eddy). See LICENSE.txt.
// Traceback uses the upstream implementation.
#include <memory>
#include <new>
#include <type_traits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <emmintrin.h>
extern "C" {
#include "hmmer.h"
#include "esl_sse.h"
}
#include "domain_rows.h"

// First call in the domain rescorer. HMMER abandons the envelope on range
// error. Check the same scale product before doing any posterior or OA work.
extern "C" int rt_domain_posterior_status(const P7_OPROFILE*, const P7_OMX* f,
                                           const P7_OMX* b, const P7_OMX*) {
    float scale = 1.0 / b->xmx[p7X_N];
    if (b->has_own_scales) {
        for (int i = 1; i <= f->L; ++i) {
            const size_t j = size_t(i) * p7X_NXCELLS + p7X_SCALE;
            scale *= f->xmx[j] / b->xmx[j];
        }
    }
    return std::isinf(scale) ? eslERANGE : eslOK;
}

namespace {
struct TransitionMasks { __m128 main[7], dd; };

}
// One buffer serves first as the rolling Backward row, then as the masks,
// directory and packed traceback payload. Reserve for dense rows but touch
// the payload only as nonzero pairs arrive.
extern "C" int rt_domain_grow(P7_OMX* bck, int width, int length, int specials) {
    const int64_t q = p7O_NQF(width);
    const int64_t vectors = 8*q + int64_t(length) * (2*q + (q+DomainRows::step-1)/DomainRows::step);
    const int rows = int((vectors + 3*q - 1) / (3*q));
    return p7_omx_GrowTo(bck, width, rows - 1, specials);
}

template<bool Compact> static int
domain_alignment(const P7_OPROFILE *om, P7_OMX *pp, P7_OMX *ox, float *ret_e)
{
  __m128 mpv, dpv, ipv;   /* previous row values                                       */
  __m128 sv;		   /* temp storage of 1 curr row value in progress              */
  __m128 xEv;		   /* E state: keeps max for Mk->E as we go                     */
  __m128 xBv;		   /* B state: splatted vector of B[i-1] for B->Mk calculations */
  __m128 dcv;
  float  *xmx = ox->xmx;
  __m128 *dpc = ox->dpf[0];        /* current row, for use in {MDI}MO(dpp,q) access macro       */
  __m128 *dpp;                     /* previous row, for use in {MDI}MO(dpp,q) access macro      */
  __m128 *ppp;			   /* quads in the <pp> posterior probability matrix            */
  const __m128 *tp;			   /* quads in the <om->tfv> transition scores                  */
  __m128 zerov = _mm_setzero_ps();
  __m128 infv  = _mm_set1_ps(-eslINFINITY);
  int M = om->M;
  int Q = p7O_NQF(M);
  int q;
  // A DD transition either passes a lane unchanged or clears it. Once
  // per profile, cache all transition masks and the mask for crossing
  // the entire stripe. Each later row reads exactly the same masks.
  std::unique_ptr<TransitionMasks[]> owned;
  TransitionMasks* storage;
  if constexpr (Compact) {
      static_assert(sizeof(TransitionMasks) == 8 * sizeof(__m128));
      storage = new (static_cast<void*>(pp->dpf[0])) TransitionMasks[Q];
  } else {
      owned.reset(new(std::nothrow) TransitionMasks[Q]);
      storage = owned.get();
      if (!storage) {
          const int status = p7_Decoding(om, ox, pp, pp);
          return status == eslOK ? p7_OptimalAccuracy(om, pp, ox, ret_e) : status;
      }
  }
  DomainRows trace(pp->dpf[0]+(Compact ? 8*Q : 0), Q, Compact ? pp->L : 0);
  // ox holds Forward, pp holds Backward. Decode the specials before OA
  // overwrites Forward. The B posterior is always zero, so its slot can
  // hold the row scale. For compact rows keep it until traceback so
  // the packed M/I products are read-only throughout the OA pass.
  float scale = 1.0 / pp->xmx[p7X_N];
  for (int state = 0; state < p7X_SCALE; ++state) pp->xmx[state] = 0;
  for (int i = 1; i <= pp->L; ++i) {
      const float* prev = ox->xmx + size_t(i-1)*p7X_NXCELLS;
      float* dest = pp->xmx + size_t(i)*p7X_NXCELLS;
      const float fscale = ox->xmx[size_t(i)*p7X_NXCELLS + p7X_SCALE];
      dest[p7X_B] = scale * fscale;
      dest[p7X_E] = 0;
      dest[p7X_N] = prev[p7X_N] * dest[p7X_N] * om->xf[p7O_N][p7O_LOOP] * scale;
      dest[p7X_J] = prev[p7X_J] * dest[p7X_J] * om->xf[p7O_J][p7O_LOOP] * scale;
      dest[p7X_C] = prev[p7X_C] * dest[p7X_C] * om->xf[p7O_C][p7O_LOOP] * scale;
      if (pp->has_own_scales) scale *= fscale / dest[p7X_SCALE];
  }
  if constexpr (!Compact) for (int q = 0; q < 3*Q; ++q) pp->dpf[0][q] = zerov;
  __m128 pass = _mm_castsi128_ps(_mm_set1_epi32(-1));
  // Interior stripes of a profile usually permit every transition. Find
  // the longest such run once; the OA rows can pass these lanes directly.
  int dense_begin = 0, dense_end = 0, run = 0;
  for (int q = 0; q < Q; ++q) {
      for (int t = 0; t < 7; ++t)
          storage[q].main[t] = _mm_cmpgt_ps(om->tfv[7*q+t], zerov);
      storage[q].dd = _mm_cmpgt_ps(om->tfv[7*Q+q], zerov);
      pass = _mm_and_ps(pass, storage[q].dd);
      __m128 all = storage[q].dd;
      for (const auto& mask : storage[q].main) all = _mm_and_ps(all, mask);
      if (_mm_movemask_ps(all) != 15) run = q+1;
      else if (q+1-run > dense_end-dense_begin) { dense_begin = run; dense_end = q+1; }
  }
  int i;
  float t1, t2;

  ox->M = om->M;
  ox->L = pp->L;
  for (q = 0; q < Q; q++) MMO(dpc, q) = IMO(dpc,q) = DMO(dpc,q) = infv;
  XMXo(0, p7X_E)    = -eslINFINITY;
  XMXo(0, p7X_N)    = 0.;
  XMXo(0, p7X_J)    = -eslINFINITY;
  XMXo(0, p7X_B)    = 0.;
  XMXo(0, p7X_C)    = -eslINFINITY;

  for (i = 1; i <= pp->L; i++)
    {
      dpp = dpc;		/* previous DP row in OA matrix */
      dpc = ox->dpf[i];   	/* current DP row in OA matrix  */
      if constexpr (!Compact) ppp = pp->dpf[i];

      float& bslot = pp->xmx[size_t(i)*p7X_NXCELLS+p7X_B];
      const __m128 weight = _mm_set1_ps(bslot);
      if constexpr (!Compact) bslot = 0;
      dcv = infv;
      __m128 ddcarry = infv;
      xEv = infv;
      xBv = _mm_set1_ps(XMXo(i-1, p7X_B));

      mpv = esl_sse_rightshift_ps(MMO(dpp,Q-1), infv);  /* Right shifts by 4 bytes. 4,8,12,x becomes x,4,8,12. */
      dpv = esl_sse_rightshift_ps(DMO(dpp,Q-1), infv);
      ipv = esl_sse_rightshift_ps(IMO(dpp,Q-1), infv);
      const __m128* product = nullptr;
      auto advance = [&](int begin, int end, auto dense) {
        for (int q = begin; q < end; ++q) {
	  // Decode the M/I posteriors where OA immediately consumes them.
          __m128 post_m, post_i;
          if constexpr (Compact) {
              if (q % DomainRows::step == 0) product = trace.get(i,q/DomainRows::step);
              if (product) {
                  post_m = _mm_mul_ps(product[0], weight);
                  post_i = _mm_mul_ps(product[1], weight);
                  product += 2;
              } else {
                  post_m = post_i = zerov;
              }
          } else {
              post_m = MMO(ppp,q) = _mm_mul_ps(_mm_mul_ps(MMO(dpc,q), MMO(ppp,q)), weight);
              post_i = IMO(ppp,q) = _mm_mul_ps(_mm_mul_ps(IMO(dpc,q), IMO(ppp,q)), weight);
              DMO(ppp,q) = zerov;
          }
          if constexpr (decltype(dense)::value) {
              sv = _mm_max_ps(_mm_max_ps(_mm_max_ps(xBv, mpv), ipv), dpv);
          } else {
              tp = storage[q].main;
              sv = _mm_and_ps(tp[p7O_BM], xBv);
              sv = _mm_max_ps(sv, _mm_and_ps(tp[p7O_MM], mpv));
              sv = _mm_max_ps(sv, _mm_and_ps(tp[p7O_IM], ipv));
              sv = _mm_max_ps(sv, _mm_and_ps(tp[p7O_DM], dpv));
          }
          sv = _mm_add_ps(sv, post_m);
	  xEv = _mm_max_ps(xEv, sv);

	  mpv = MMO(dpp,q);
	  dpv = DMO(dpp,q);
	  ipv = IMO(dpp,q);

	  MMO(dpc,q) = sv;
	  // First D prefix, fused with the M/I stores while the row is hot.
          const __m128 del = _mm_max_ps(ddcarry, dcv);
          DMO(dpc,q) = del;
          xEv = _mm_max_ps(xEv, del);
          if constexpr (decltype(dense)::value) ddcarry = del;
          else ddcarry = _mm_and_ps(storage[q].dd, del);

          if constexpr (decltype(dense)::value) {
              dcv = sv;
              sv = _mm_max_ps(mpv, ipv);
          } else {
              dcv = _mm_and_ps(tp[p7O_MD], sv);
              sv = _mm_max_ps(_mm_and_ps(tp[p7O_MI], mpv), _mm_and_ps(tp[p7O_II], ipv));
          }
          IMO(dpc,q) = _mm_add_ps(sv, post_i);
        }
      };
      advance(0, dense_begin, std::false_type{});
      advance(dense_begin, dense_end, std::true_type{});
      advance(dense_end, Q, std::false_type{});

      // With unknown incoming deletion at q=0 each lane has already
      // accumulated its own maximum. Its transfer function is
      // max(local_end, incoming & pass). Propagate the end values over
      // the three lane boundaries, including the last M->D transitions.
      const __m128 first = esl_sse_rightshift_ps(_mm_max_ps(dcv, ddcarry), infv);
      const __m128 second = esl_sse_rightshift_ps(_mm_and_ps(first, pass), infv);
      const __m128 third = esl_sse_rightshift_ps(_mm_and_ps(second, pass), infv);
      dcv = _mm_max_ps(third, _mm_max_ps(second, first));
      for (q = 0; q < Q; ++q) {
          const __m128 local = DMO(dpc,q);
          // The remaining prefix already includes every path through this
          // local maximum. Rejoining it makes the rest of the row final.
          if (!_mm_movemask_ps(_mm_cmpnle_ps(dcv, local))) break;
          DMO(dpc,q) = _mm_max_ps(dcv, local);
          xEv = _mm_max_ps(xEv, DMO(dpc,q));
          dcv = _mm_and_ps(storage[q].dd, dcv);
      }

      /* Specials */
      esl_sse_hmax_ps(xEv, &(XMXo(i,p7X_E)));

      t1 = ( (om->xf[p7O_J][p7O_LOOP] == 0.0) ? 0.0 : ox->xmx[(i-1)*p7X_NXCELLS+p7X_J] + pp->xmx[i*p7X_NXCELLS+p7X_J]);
      t2 = ( (om->xf[p7O_E][p7O_LOOP] == 0.0) ? 0.0 : ox->xmx[   i *p7X_NXCELLS+p7X_E]);
      ox->xmx[i*p7X_NXCELLS+p7X_J] = ESL_MAX(t1, t2);

      t1 = ( (om->xf[p7O_C][p7O_LOOP] == 0.0) ? 0.0 : ox->xmx[(i-1)*p7X_NXCELLS+p7X_C] + pp->xmx[i*p7X_NXCELLS+p7X_C]);
      t2 = ( (om->xf[p7O_E][p7O_MOVE] == 0.0) ? 0.0 : ox->xmx[   i *p7X_NXCELLS+p7X_E]);
      ox->xmx[i*p7X_NXCELLS+p7X_C] = ESL_MAX(t1, t2);

      ox->xmx[i*p7X_NXCELLS+p7X_N] = ((om->xf[p7O_N][p7O_LOOP] == 0.0) ? 0.0 : ox->xmx[(i-1)*p7X_NXCELLS+p7X_N] + pp->xmx[i*p7X_NXCELLS+p7X_N]);

      t1 = ( (om->xf[p7O_N][p7O_MOVE] == 0.0) ? 0.0 : ox->xmx[i*p7X_NXCELLS+p7X_N]);
      t2 = ( (om->xf[p7O_J][p7O_MOVE] == 0.0) ? 0.0 : ox->xmx[i*p7X_NXCELLS+p7X_J]);
      ox->xmx[i*p7X_NXCELLS+p7X_B] = ESL_MAX(t1, t2);
    }

  *ret_e = ox->xmx[pp->L*p7X_NXCELLS+p7X_C];
  return eslOK;
}

extern "C" int rt_domain_alignment(const P7_OPROFILE* om, P7_OMX* pp, P7_OMX* ox, float* score) {
    return domain_alignment<false>(om, pp, ox, score);
}

extern "C" int rt_domain_compact_alignment(const P7_OPROFILE* om, P7_OMX* pp, P7_OMX* ox, float* score) {
    return domain_alignment<true>(om, pp, ox, score);
}

extern "C" int rt_domain_trace(const P7_OPROFILE* om, P7_OMX* pp, P7_OMX* ox, P7_TRACE* tr) {
    // HMMER selects the path from OA and the posterior specials. M/I probabilities
    // only annotate that path. Give the walk valid rows, then restore each
    // M/I annotation from the packed products and the saved row scale.
    P7_OMX view = *pp;
    view.dpf = ox->dpf;
    const int status = p7_OATrace(om, &view, ox, tr);
    if (status != eslOK) return status;
    const int Q = p7O_NQF(om->M);
    const DomainRows post(pp->dpf[0]+8*Q,Q,pp->L);
    for (int z = 0; z < tr->N; ++z) {
        if (tr->st[z] != p7T_M && tr->st[z] != p7T_I) continue;
        const int i = tr->i[z];
        tr->pp[z] = post.product(i, tr->k[z], tr->st[z] == p7T_I) * pp->xmx[size_t(i)*p7X_NXCELLS + p7X_B];
    }
    return eslOK;
}
