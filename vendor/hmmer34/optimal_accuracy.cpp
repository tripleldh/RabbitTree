// Domain posterior decoding and optimal-accuracy DP fill, adapted from
// HMMER 3.4 src/impl_sse/decoding.c and optacc.c (S. Eddy). See LICENSE.txt.
// Traceback uses the upstream implementation.
#include <memory>
#include <cmath>
#include <emmintrin.h>
extern "C" {
#include "hmmer.h"
#include "esl_sse.h"
}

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

extern "C" int
rt_domain_alignment(const P7_OPROFILE *om, P7_OMX *pp, P7_OMX *ox, float *ret_e)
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
  std::unique_ptr<TransitionMasks[]> storage(new(std::nothrow) TransitionMasks[Q]);
  if (!storage) {
      const int status = p7_Decoding(om, ox, pp, pp);
      return status == eslOK ? p7_OptimalAccuracy(om, pp, ox, ret_e) : status;
  }
  // ox holds Forward, pp holds Backward. Decode the specials before OA
  // overwrites Forward. The B posterior is always zero, so its slot can
  // hold the row scale until the row is consumed and then be restored.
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
  for (int q = 0; q < 3*Q; ++q) pp->dpf[0][q] = zerov;
  __m128 pass = _mm_castsi128_ps(_mm_set1_epi32(-1));
  for (int q = 0; q < Q; ++q) {
      for (int t = 0; t < 7; ++t)
          storage[q].main[t] = _mm_cmpgt_ps(om->tfv[7*q+t], zerov);
      storage[q].dd = _mm_cmpgt_ps(om->tfv[7*Q+q], zerov);
      pass = _mm_and_ps(pass, storage[q].dd);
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
      ppp = pp->dpf[i];		/* current row in the posterior probabilities per position */

      float& bslot = pp->xmx[size_t(i)*p7X_NXCELLS+p7X_B];
      const __m128 weight = _mm_set1_ps(bslot);
      bslot = 0;
      dcv = infv;
      xEv = infv;
      xBv = _mm_set1_ps(XMXo(i-1, p7X_B));

      mpv = esl_sse_rightshift_ps(MMO(dpp,Q-1), infv);  /* Right shifts by 4 bytes. 4,8,12,x becomes x,4,8,12. */
      dpv = esl_sse_rightshift_ps(DMO(dpp,Q-1), infv);
      ipv = esl_sse_rightshift_ps(IMO(dpp,Q-1), infv);
      for (q = 0; q < Q; q++)
	{
	  // Decode the M/I posteriors where OA immediately consumes them.
          // Both arrays are kept for the pinned upstream traceback.
          ppp[0] = _mm_mul_ps(_mm_mul_ps(MMO(dpc,q), ppp[0]), weight);
          ppp[1] = zerov;
          ppp[2] = _mm_mul_ps(_mm_mul_ps(IMO(dpc,q), ppp[2]), weight);
          tp = storage[q].main;
	  sv  =                _mm_and_ps(*tp, xBv);  tp++;
	  sv  = _mm_max_ps(sv, _mm_and_ps(*tp, mpv)); tp++;
	  sv  = _mm_max_ps(sv, _mm_and_ps(*tp, ipv)); tp++;
	  sv  = _mm_max_ps(sv, _mm_and_ps(*tp, dpv)); tp++;
	  sv  = _mm_add_ps(sv, *ppp);                                      ppp += 2;
	  xEv = _mm_max_ps(xEv, sv);

	  mpv = MMO(dpp,q);
	  dpv = DMO(dpp,q);
	  ipv = IMO(dpp,q);

	  MMO(dpc,q) = sv;
	  DMO(dpc,q) = dcv;

	  dcv = _mm_and_ps(*tp, sv); tp++;

	  sv         =                _mm_and_ps(*tp, mpv);   tp++;
	  sv         = _mm_max_ps(sv, _mm_and_ps(*tp, ipv));  tp++;
	  IMO(dpc,q) = _mm_add_ps(sv, *ppp);                                       ppp++;
	}

      /* dcv has carried through from end of q loop above; store it
       * in first pass, we add M->D and D->D path into DMX
       */
      dcv = esl_sse_rightshift_ps(dcv, infv);
      for (q = 0; q < Q; ++q) {
          DMO(dpc, q) = _mm_max_ps(dcv, DMO(dpc, q));
          dcv = _mm_and_ps(storage[q].dd, DMO(dpc,q));
      }
      // The three remaining passes only propagate a masked carry. Compute
      // their incoming lanes at q=0 and combine them before scanning.
      // Both possible masks (all bits or zero) distribute over maximum.
      const __m128 first = esl_sse_rightshift_ps(dcv, infv);
      const __m128 second = esl_sse_rightshift_ps(_mm_and_ps(first, pass), infv);
      const __m128 third = esl_sse_rightshift_ps(_mm_and_ps(second, pass), infv);
      dcv = _mm_max_ps(third, _mm_max_ps(second, first));
      for (q = 0; q < Q; ++q) {
          DMO(dpc,q) = _mm_max_ps(dcv, DMO(dpc,q));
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
