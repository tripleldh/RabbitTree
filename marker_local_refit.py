"""Optional numerical scoring audit on fixed NNI/SPR candidates.

Refit each NNI edge's three topologies over the identical five-edge scope;
each SPR keeps its own original scope. Candidate coverage, proposal/check
markers, F81, thresholds and conflicts are unchanged. More coordinate sweeps
do not establish a global likelihood optimum or biological accuracy.
"""
from collections import OrderedDict
import copy
from pathlib import Path
import time

from marker_pooled import split_sequences
from marker_spr import load_graph, export_graph, patch_edges
from marker_nni_audit import selection_trace
from _marker_refine import scope_fixed, refine


def local_groups(candidates):
    groups = OrderedDict()
    for i, row in enumerate(candidates):
        if row['candidate_id'] != i:
            raise ValueError('Consecutive fixed candidate ids required')
        s = row['descriptor']
        key = ('NNI', s[1]) if s[0] == 0 else ('SPR', i)
        groups.setdefault(key, []).append(i)
    return list(groups.values())


def infer_local_refit(labels, sequences, ranges, split, initial, frozen, output_dir,
                      *, threads=128, sweeps=20):
    start = time.perf_counter()
    if not 1 <= sweeps <= 20:
        raise ValueError('Supported bounded numerical audit: 1..20 sweeps')
    folder = Path(output_dir)
    folder.mkdir(exist_ok=False)
    a, b, _, _, pi = split_sequences(sequences, ranges, split)
    if list(pi) != list(frozen['frequencies']):
        raise ValueError('Fixed proposal-model frequencies changed')
    leaves, edges = load_graph(initial, labels)
    candidates = copy.deepcopy(frozen['candidates'])
    groups = local_groups(candidates)
    scores = scope_fixed(a, b, leaves, edges, pi, [r['descriptor'] for r in candidates],
                         groups, sweeps, threads)
    for row, score in zip(candidates, scores['candidates']):
        if row['candidate_id'] != score['candidate_id']:
            raise AssertionError('Candidate order changed')
        original = {x[0] for x in row['after_patch']}
        if {x[0] for x in score['after_patch']} != original:
            raise AssertionError('Refit changed the affected edge scope')
        row.update(score)
        row['before_patch'] = scores['groups'][score['scope_id']]['before_patch']
        # These fields refer to the old scores/parameters, not this refit.
        for key in ('check_marker_gains', 'decision', 'pooled_rank_diagnostic_only', 'tree'):
            row.pop(key, None)
    ranked = sorted(range(len(candidates)), key=lambda i: -candidates[i]['propose_gain'])
    compatible = []
    for i in ranked:
        row = candidates[i]
        if row['propose_gain'] > 1 and row['pooled_gain'] > 1 and not any(
                j in row['conflicts'] for j in compatible):
            compatible.append(i)
    initial_a = frozen['initial_propose_ll']
    initial_b = frozen['initial_check_ll']
    count = len(compatible)
    accepted, attempts = [], []
    output, after_a, after_b = edges, initial_a, initial_b
    while count:
        trial = edges
        for i in compatible[:count]:
            trial = patch_edges(trial, candidates[i]['after_patch'])
        # Independent complete-tree pruning, not the sum of local gains.
        score_a = refine(a, leaves, trial, pi, threads, 0, 1)['initial_log_likelihood']
        score_b = refine(b, leaves, trial, pi, threads, 0, 1)['initial_log_likelihood']
        attempts.append(dict(count=count, propose_ll=score_a, check_ll=score_b))
        if score_a+score_b > initial_a+initial_b+1e-4:
            accepted = compatible[:count]
            output, after_a, after_b = trial, score_a, score_b
            break
        count //= 2
    export_graph(labels, leaves, output, folder/'tree.nwk')
    result = dict(candidates=candidates, ranked_candidate_ids=ranked,
                  accepted_candidate_ids=accepted, compatible_candidate_ids=compatible,
                  full_likelihood_attempts=attempts, initial_propose_ll=initial_a, initial_check_ll=initial_b,
                  final_propose_ll=after_a, final_check_ll=after_b, frequencies=pi,
                  tree=str(folder/'tree.nwk'), groups=scores['groups'], sweeps=sweeps,
                  inference_seconds=time.perf_counter()-start, native_seconds=scores['native_seconds'],
                  unique_candidates=len(candidates), fit_seconds=scores['fit_seconds'],
                  reference_used=False, production_defaults_unchanged=True,
                  rules='Same candidate set, F81 proposal fit, check panel, thresholds and conflicts; '
                        'fixed local scope, edge-ID ordered coordinate sweeps; apply re-fitted local lengths',
                  timing_scope='Fixed candidates and cached alignment, NOT FASTA-to-tree')
    traces = selection_trace(result)
    for row in candidates:
        row['decision'] = traces[row['candidate_id']]
    return result
