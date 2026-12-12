/* Use the two adjacent decoding and alignment calls of HMMER 3.4's domain
 * rescorer as a single streaming consumer of its forward/backward matrices.
 * The build also selects rolling rows for the rescorer's final bias score.
 * These adaptations are local to the domain rescorer. */
#include "hmmer.h"
int rt_domain_posterior_status(const P7_OPROFILE*, const P7_OMX*, const P7_OMX*, const P7_OMX*);
int rt_domain_alignment(const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_grow(P7_OMX*, int, int, int);
int rt_domain_forward(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, float*);
int rt_domain_backward(const ESL_DSQ*, int, const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_compact_alignment(const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
int rt_domain_trace(const P7_OPROFILE*, P7_OMX*, P7_OMX*, P7_TRACE*);
int rt_domain_samples(P7_DOMAINDEF*, const P7_OPROFILE*, const P7_OMX*, int, int);
/* Only long-target domains finish with traceback. Other consumers can still
 * request the dense posterior matrix for null2 expectation. */
#define p7_omx_GrowTo(ox,m,l,x) do { \
    int growth_status = long_target && (ox) == bck ? rt_domain_grow(ox,m,l,x) : p7_omx_GrowTo(ox,m,l,x); \
    if (growth_status != eslOK) return growth_status; \
} while (0)
#define p7_Backward(d,l,o,f,b,s) (long_target ? rt_domain_backward(d,l,o,f,b,s) : p7_Backward(d,l,o,f,b,s))
#define p7_Decoding rt_domain_posterior_status
#define p7_OptimalAccuracy(o,p,f,s) (long_target ? rt_domain_compact_alignment(o,p,f,s) : rt_domain_alignment(o,p,f,s))
#define p7_OATrace(o,p,f,t) (long_target ? rt_domain_trace(o,p,f,t) : p7_OATrace(o,p,f,t))
#include "domain_impl.inc"
