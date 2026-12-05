"""Experimental marker-scale correction from nucleotide counts only.

This is a falsifiable multiplicative approximation, not an evolutionary model.
Fit on a separate, nearly complete panel. No taxonomy or reference trees enter
the fit. Saturation and within-marker ascertainment can violate the model.
"""
import numpy as np


def _counts(mismatch, observed):
    m, n = np.asarray(mismatch, dtype=np.float64), np.asarray(observed, dtype=np.float64)
    if m.shape != n.shape or m.ndim < 2 or not m.shape[0]:
        raise ValueError('Counts need identical (markers, comparisons...) shapes')
    if not np.isfinite(m).all() or not np.isfinite(n).all() or (m < 0).any() or (n < 0).any() or (m > n).any():
        raise ValueError('Finite counts satisfying 0 <= mismatch <= observed required')
    return m, n


def fit_scales(mismatch, observed, panel_widths):
    """One fixed weighted least-squares slope per marker, through the origin.

    d_p is the original pooled p-distance of training pair p. Minimize
    sum_p n_gp * (m_gp/n_gp - r_g*d_p)^2. Normalize the slopes by the
    fixed profile-column lengths, so sum_g L_g*r_g / sum_g L_g == 1.
    No intercept, shrinkage, clipping, distance-bin-specific fit, or tuning.
    """
    m, n = _counts(mismatch, observed)
    if m.ndim != 2:
        raise ValueError('Training counts must be markers by unique genome pairs')
    widths = np.asarray(panel_widths, dtype=np.float64)
    if widths.shape != (m.shape[0],) or not np.isfinite(widths).all() or (widths <= 0).any():
        raise ValueError('Positive fixed panel widths required')
    total = n.sum(axis=0)
    if (total <= 0).any():
        raise ValueError('Training pair has no comparable sites')
    distance = m.sum(axis=0)/total
    numerator = (m * distance).sum(axis=1)
    denominator = (n * distance**2).sum(axis=1)
    if (denominator <= 0).any() or (numerator <= 0).any():
        raise ValueError('Insufficient variable training evidence for a positive marker scale')
    slopes = numerator/denominator
    normalization = float(np.dot(widths, slopes)/widths.sum())
    scales = slopes/normalization
    return scales, dict(training_pairs=m.shape[1], markers=m.shape[0],
        zero_distance_training_pairs=int((distance == 0).sum()),
        raw_slopes=slopes.tolist(), normalization=normalization,
        normalized_length_weighted_mean=float(np.dot(widths, scales)/widths.sum()),
        interpretation='Observed p-distance scale under a linear approximation, not a mutation-rate estimate')


def scaled_distance(mismatch, observed, scales):
    m, n = _counts(mismatch, observed)
    scales = np.asarray(scales, dtype=np.float64)
    if scales.shape != (m.shape[0],) or not np.isfinite(scales).all() or (scales <= 0).any():
        raise ValueError('A finite positive scale is required for each marker')
    denominator = np.tensordot(scales, n, axes=(0, 0))
    distance = np.full(denominator.shape, np.nan, dtype=np.float64)
    np.divide(m.sum(axis=0), denominator, out=distance, where=denominator > 0)
    # Do not invent observations or clip distances to [0, 1]. Report violations.
    return distance


def weighted_overlap(sequences, partitions, scales):
    """Exact weighted denominator, sharing equal validity masks within markers.

    Only the validity plane is needed here, not nucleotide identities. Reuse
    the pooled mismatch count from dna_distance instead of recounting every
    marker's mismatches for all genome pairs. This optimization is independent
    of whether the experimental scale model improves biological accuracy.
    """
    from dna_distance import _bits

    if not sequences or not sequences[0]:
        raise ValueError('Nonempty DNA alignment required')
    width = len(sequences[0])
    if width > np.iinfo(np.uint32).max or any(len(s) != width for s in sequences):
        raise ValueError('Equal, uint32-countable alignment lengths required')
    scales = np.asarray(scales, dtype=np.float64)
    if scales.shape != (len(partitions),) or not np.isfinite(scales).all() or (scales <= 0).any():
        raise ValueError('Positive scales matching partitions required')
    cursor, names = 0, set()
    for name, start, end in partitions:
        if name in names or start != cursor or end <= start or end > width:
            raise ValueError('Named partitions must cover all columns consecutively, exactly once')
        cursor = end
        names.add(name)
    if cursor != width:
        raise ValueError('Partitions do not cover the full alignment')
    normalized = []
    for sequence in sequences:
        if not sequence.isascii() or set(sequence.upper()) - set('ACGTRYSWKMBDHVN-?.'):
            raise ValueError('Invalid DNA alignment character')
        normalized.append(sequence.upper())
    chars = np.frombuffer(''.join(normalized).encode('ascii'), dtype=np.uint8).reshape(len(sequences), width)
    valid = np.isin(chars, list(b'ACGT'))
    weighted = np.zeros((len(sequences), len(sequences)), dtype=np.float64)
    observed = np.zeros(weighted.shape, dtype=np.uint32)
    metadata = []
    for g, (name, start, end) in enumerate(partitions):
        patterns, lookup, inverse = [], {}, []
        for row in valid[:, start:end]:
            bits = _bits(row)
            index = lookup.get(bits)
            if index is None:
                index = len(patterns)
                lookup[bits] = index
                patterns.append(bits)
            inverse.append(index)
        counts = np.zeros((len(patterns), len(patterns)), dtype=np.uint32)
        for i, left in enumerate(patterns):
            counts[i, i] = left.bit_count()
            for j in range(i):
                counts[i, j] = counts[j, i] = (left & patterns[j]).bit_count()
        inverse = np.asarray(inverse, dtype=np.intp)
        expanded = counts[np.ix_(inverse, inverse)]
        observed += expanded
        weighted += scales[g]*expanded
        metadata.append(dict(marker=name, unique_validity_masks=len(patterns),
                             distinct_mask_pairs=len(patterns)*(len(patterns)-1)//2))
    return weighted, observed, metadata
