"""Optional finite BinDash distance estimates; no reference-tree information.

The regularized model treats equal-bin counts as binomial observations. This is
a WORKING model, not a claim that densified BinDash bins are independent, nor a
calibrated posterior probability of biological homology. It supplies a finite
point estimate when the observed matching signal is weak, without changing the
sketches or replacing missing observations with a hand-picked distance cap.
"""
import numpy as np


def regularized_lookup(bins, k, bits=16):
    """Truncated-Jeffreys posterior mean Jaccard, followed by Mash transform.

    M|p ~ Binomial(B,p), p=c+(1-c)J and c=2**(-bits). The working prior is
    Beta(1/2,1/2) on p restricted to p>=c. Let a=M+1/2, b=B-M+1/2 and S be
    the beta survival function. Then E[p|M] = a/(a+b)*S(c;a+1,b)/S(c;a,b).
    Use J=(E[p|M]-c)/(1-c). Identical signatures retain distance zero.
    SciPy is imported only when this explicitly selected model is requested.
    """
    if not isinstance(bins, int) or bins < 64 or bins % 64 or not 1 <= k <= 32 or not 1 <= bits <= 64:
        raise ValueError('Invalid bins, nucleotide k or bit width')
    from scipy.special import betaincc
    count = np.arange(bins + 1, dtype=np.float64)
    a, b = count + .5, bins - count + .5
    collision = 2. ** -bits
    normalizer = betaincc(a, b, collision)
    if not np.isfinite(normalizer).all() or (normalizer <= 0).any():
        raise ValueError('Regularized distance normalization failed')
    mean_p = a / (a + b) * betaincc(a + 1, b, collision) / normalizer
    jaccard = (mean_p - collision) / (1 - collision)
    if not np.isfinite(jaccard).all() or (jaccard <= 0).any() or (jaccard > 1).any():
        raise ValueError('Regularized Jaccard estimate out of range')
    distances = np.clip(-np.log(2 * jaccard / (1 + jaccard)) / k, 0, 1)
    distances[-1] = 0
    if not np.isfinite(distances).all() or (np.diff(distances) > 0).any():
        raise ValueError('Regularized distances are not finite and monotone')
    return distances
