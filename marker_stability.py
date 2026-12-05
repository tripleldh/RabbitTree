"""Residue-pair stability diagnostics; never infer reliability from column IDs.

Rows contain original, coding-oriented CDS residue offsets, with -1 denoting
unobserved positions. A fixed row identity supplies accession, locus and strand.
No taxonomy, reference topology or nucleotide state enters these operations.
"""
from collections import Counter, defaultdict

import numpy as np


def residue_coordinates(aligned, original):
    if aligned.replace('-', '').replace('.', '').upper() != original.upper():
        raise ValueError('Alignment must preserve the original CDS exactly')
    result = np.full(len(aligned), -1, dtype=np.int64)
    offset = 0
    for col, base in enumerate(aligned):
        if base not in '.-':
            result[col] = offset
            offset += 1
    return result


def compare_pairs(original_left, original_right, alternative_left, alternative_right):
    """Classify each original residue pair: retained=0, conflict=1, unknown=2.

    A gap, low-confidence cell or absent left residue is unknown, never evidence
    of a conflict. Returns the alternative right residue as an audit witness.
    Joint movement to another alignment column leaves the pair unchanged.
    """
    old_a, old_b, new_a, new_b = map(np.asarray, (original_left, original_right,
                                                alternative_left, alternative_right))
    if old_a.shape != old_b.shape or new_a.shape != new_b.shape:
        raise ValueError('Paired coordinate rows must have matching widths')
    present = new_a >= 0
    if len(set(new_a[present].tolist())) != int(present.sum()):
        raise ValueError('An original residue cannot appear in two columns')
    lookup = dict(zip(new_a[present].tolist(), new_b[present].tolist()))
    partner = np.asarray([lookup.get(int(x), -1) if x >= 0 else -1 for x in old_a])
    result = np.full(old_a.shape, 2, dtype=np.uint8)
    observed = (old_a >= 0) & (old_b >= 0) & (partner >= 0)
    result[observed] = np.where(partner[observed] == old_b[observed], 0, 1)
    return result, partner


def codon_units(coordinate_rows):
    """Link retained phase1/2 columns representing a reference CDS codon.

    The result is a closure across all supplied reference rows. Usually a unit
    has two columns; singleton/incompatible larger units remain explicit.
    """
    rows = np.asarray(coordinate_rows, dtype=np.int64)
    if rows.ndim != 2:
        raise ValueError('A reference-by-column coordinate array is required')
    width = rows.shape[1]
    parent = list(range(width))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for row in rows:
        seen = {}
        for col, residue in enumerate(row):
            if residue < 0:
                continue
            if residue % 3 == 2:
                raise ValueError('Only original CDS phase1/2 columns belong in this mask')
            codon = int(residue // 3)
            if codon in seen:
                a, b = root(col), root(seen[codon])
                if a != b:
                    parent[max(a, b)] = min(a, b)
            else:
                seen[codon] = col
    groups = defaultdict(list)
    for col in range(width):
        groups[root(col)].append(col)
    units = list(groups.values())
    unit_ids = np.empty(width, dtype=np.int64)
    boundaries = np.ones(width+1, dtype=bool)
    for i, unit in enumerate(units):
        unit_ids[unit] = i
        boundaries[min(unit)+1:max(unit)+1] = False
    return unit_ids, boundaries, units


def codon_closure(mask, unit_ids):
    mask, unit_ids = np.asarray(mask, dtype=bool), np.asarray(unit_ids)
    if mask.shape != unit_ids.shape:
        raise ValueError('Mask and codon-unit vectors must match')
    return np.isin(unit_ids, np.unique(unit_ids[mask]))


def runs(mask):
    padded = np.r_[False, np.asarray(mask, dtype=bool), False].astype(np.int8)
    transitions = np.diff(padded)
    return list(zip(np.flatnonzero(transitions == 1), np.flatnonzero(transitions == -1)))


def matched_blocks(target, observed_counts, samples, boundaries, seed,
                   max_attempts=100, mean_missing_tolerance=.01, phases=None):
    """Random block control with exact deletion/run lengths and missingness bins.

    Each proposed interval has the same 10-percentage-point missingness-bin
    histogram as its matched target interval, plus <=1 percentage point mean
    missingness difference. Optional boundary restrictions and exact phase
    patterns are respected. Blocks cannot touch. The experiment must state
    which boundary constraints it supplies: matching phase patterns alone is
    not equivalent to completing every reference-dependent codon grouping.
    Reference-score data are neither accepted nor accessed. Original positions
    remain legal controls; overlap and constrained/random-degenerate cases are
    reported. No precision claim is made when only the original mask is feasible.
    """
    target = np.asarray(target, dtype=bool)
    counts = np.asarray(observed_counts, dtype=np.int64)
    boundaries = np.asarray(boundaries, dtype=bool)
    phases = None if phases is None else np.asarray(phases)
    if counts.shape != target.shape or boundaries.shape != (len(target)+1,):
        raise ValueError('Incompatible control-mask inputs')
    if samples <= 0 or (counts < 0).any() or (counts > samples).any():
        raise ValueError('Invalid observed counts')
    if phases is not None and (phases.shape != target.shape or not np.isin(phases,[1,2]).all()):
        raise ValueError('Only known first/second-position phase patterns allowed')
    intervals = runs(target)
    if not intervals:
        return target.copy(), dict(blocks=0, overlap_fraction=0.0, changed=False)
    missing = samples-counts
    bins = np.minimum(10, missing*10//samples)
    prefix = np.vstack([np.r_[0, np.cumsum(bins == b)] for b in range(11)])
    totals = np.r_[0, np.cumsum(missing)]
    candidates = []
    for start, stop in intervals:
        length = stop-start
        starts = np.arange(len(target)-length+1)
        hist = prefix[:, stop]-prefix[:, start]
        keep = boundaries[starts] & boundaries[starts+length]
        if phases is not None:
            keep &= (np.lib.stride_tricks.sliding_window_view(phases,length)==phases[start:stop]).all(axis=1)
        keep &= ((prefix[:, starts+length]-prefix[:, starts]) == hist[:, None]).all(axis=0)
        keep &= abs(totals[starts+length]-totals[starts]-(totals[stop]-totals[start])) <= samples*length*mean_missing_tolerance + 1e-9
        eligible = starts[keep]
        if start not in eligible:
            raise ValueError('Target is not codon-complete or matchable')
        candidates.append(eligible)
    rng = np.random.default_rng(seed)
    order = sorted(range(len(intervals)), key=lambda i: (len(candidates[i]), -(intervals[i][1]-intervals[i][0]), i))
    chosen = None
    for attempt in range(max_attempts):
        occupied = np.zeros(len(target), dtype=bool)
        selected = []
        for i in order:
            length = intervals[i][1]-intervals[i][0]
            allowed = [int(s) for s in candidates[i]
                       if not occupied[max(0, s-1):min(len(target), s+length+1)].any()]
            if not allowed:
                break
            start = allowed[int(rng.integers(len(allowed)))]
            occupied[start:start+length] = True
            selected.append((i, start, start+length))
        else:
            chosen = occupied, selected, attempt+1
            break
    if chosen is None:
        raise ValueError('Cannot generate a matched random control within fixed attempts')
    mask, selected, attempts = chosen
    assert int(mask.sum()) == int(target.sum())
    assert Counter(b-a for a,b in runs(mask)) == Counter(b-a for a,b in intervals)
    assert Counter(bins[mask]) == Counter(bins[target])
    return mask, dict(blocks=len(intervals), attempts=attempts,
        candidate_positions=[len(x) for x in candidates],
        overlap_fraction=float((mask & target).sum()/target.sum()), changed=bool((mask != target).any()),
        target_missing_rate=float(missing[target].mean()/samples),
        control_missing_rate=float(missing[mask].mean()/samples),
        assignments=[dict(target_start=int(intervals[i][0]),target_stop=int(intervals[i][1]),
                          random_start=int(a),random_stop=int(b)) for i,a,b in selected])
