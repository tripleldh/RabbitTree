/* Use the two adjacent decoding and alignment calls of HMMER 3.4's domain
 * rescorer as a single streaming consumer of its forward/backward matrices.
 * Scope these adapters to this translation unit. The public HMMER decoding
 * routines and all other callers retain their normal matrix contracts. */
#include "hmmer.h"
int rt_domain_posterior_status(const P7_OPROFILE*, const P7_OMX*, const P7_OMX*, const P7_OMX*);
int rt_domain_alignment(const P7_OPROFILE*, P7_OMX*, P7_OMX*, float*);
#define p7_Decoding rt_domain_posterior_status
#define p7_OptimalAccuracy rt_domain_alignment
#include "p7_domaindef.c"
