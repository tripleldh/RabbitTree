"""Exhaustive one-step NNI scoring diagnostic, NOT a production default.

Every internal edge contributes both alternatives. Nomination, fitting and
selection receive only DNA and the full input tree. A reference tree is never
an input. Scores and complete output trees can subsequently be evaluated with
an independently frozen reference/quartet set.

The compact control retains the same first N edges and SPRs as a paired-budget
run but only the preferred alternative on each edge. It isolates removing
low-ranked edges from the effect of retaining second alternatives.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import time

from dna_distance import read_alignment
from marker_budget import generate
from marker_pooled import infer_fixed
from marker_spr import load_graph
from nni_reachability import FullTreeNNI


def specifications(nomination, *, compact_edges=None, spr_slots=16):
    """Stable cheap edge order; all alternatives survive in exhaustive mode."""
    rows = nomination['nni']['edges']
    ids = [r['edge_id'] for r in rows]
    if len(ids) != len(set(ids)) or not rows:
        raise ValueError('Unique, nonempty internal-edge list required')
    if spr_slots < 0 or spr_slots > len(nomination['spr']):
        raise ValueError('Not enough SPRs for the frozen quota')
    if compact_edges is not None:
        if not 0 < compact_edges <= len(rows):
            raise ValueError('Invalid compact edge count')
        rows = rows[:compact_edges]
    specs = [[0, r['edge_id'], alt, 0] for r in rows
             for alt in ((1, 2) if compact_edges is None else (r['preferred_alternative'],))]
    specs += [r['descriptor'] for r in nomination['spr'][:spr_slots]]
    if len(set(map(tuple, specs))) != len(specs):
        raise ValueError('Repeated candidate descriptor')
    return specs


def selection_trace(inference):
    """Replay exactly the native pooled thresholds, ordering and conflict rule.

    Final full-tree rollback keeps a prefix of the compatible list, not
    necessarily every move that passed a local score check. Record both.
    """
    rows = inference['candidates']
    ranked = inference['ranked_candidate_ids']
    if [r['candidate_id'] for r in rows] != list(range(len(rows))) or sorted(ranked) != list(range(len(rows))):
        raise ValueError('Complete consecutive candidate ids and ranking required')
    accepted = inference['accepted_candidate_ids']
    accepted_set = set(accepted)
    chosen, traces = [], {}
    for rank, i in enumerate(ranked):
        row = rows[i]
        if not all(math.isfinite(row[k]) for k in ('propose_gain', 'check_gain', 'pooled_gain')):
            raise ValueError('Nonfinite score cannot be audited')
        blockers = [j for j in chosen if j in row['conflicts']]
        if not row['propose_gain'] > 1:
            stage = 'proposal_gain_threshold'
        elif not row['pooled_gain'] > 1:
            stage = 'pooled_gain_threshold'
        elif blockers:
            stage = 'conflict'
        else:
            chosen.append(i)
            stage = 'accepted' if i in accepted_set else 'full_tree_rollback'
        traces[i] = dict(proposal_rank=rank, first_loss_or_acceptance=stage,
                         passed_proposal=row['propose_gain'] > 1,
                         passed_pooled=row['pooled_gain'] > 1,
                         positive_check_gain=row['check_gain'] > 0,
                         blockers=blockers if stage == 'conflict' else [],
                         blockers_in_final_tree=[j for j in blockers if j in accepted_set]
                         if stage == 'conflict' else [])
    if accepted != chosen[:len(accepted)]:
        raise ValueError('Native selection differs from expected compatible prefix')
    return traces


def annotate(inference, nomination):
    by_edge = {r['edge_id']: r for r in nomination['nni']['edges']}
    traces = selection_trace(inference)
    pooled_ranks = {r['candidate_id']: i for i, r in enumerate(
        sorted(inference['candidates'], key=lambda r: -r['pooled_gain']))}
    for row in inference['candidates']:
        i = row['candidate_id']
        row['decision'] = traces[i]
        row['pooled_rank_diagnostic_only'] = pooled_ranks[i]
        if row['type'] == 'NNI':
            edge, alt = row['descriptor'][1:3]
            n = by_edge[edge]
            row['prescreen'] = dict(edge_rank=n['edge_rank'],
                edge_score=n['edge_score'], preferred_alternative=n['preferred_alternative'],
                alternative_gain=n['prescreen_gains'][alt-1])
    return inference


def run(labels, sequences, ranges, split, initial, output_dir, *, threads=128,
        compact_edges=24, spr_slots=16):
    folder = Path(output_dir)
    folder.mkdir(exist_ok=False)
    start = time.perf_counter()
    leaves, edges = load_graph(initial, labels)
    FullTreeNNI(leaves, edges)  # Verify the FULL unrooted binary input.
    nomination = generate(labels, sequences, ranges, split, initial, threads)
    if len(nomination['nni']['edges']) != len(labels)-3:
        raise ValueError('Unexpected number of internal edges')
    (folder/'nomination.json').write_text(json.dumps(nomination, indent=2)+'\n')
    plans = dict(compact_single=specifications(nomination, compact_edges=compact_edges, spr_slots=spr_slots),
                 exhaustive=specifications(nomination, spr_slots=spr_slots))
    results = {}
    for mode, specs in plans.items():
        result = infer_fixed(labels, sequences, ranges, split, initial, specs, folder/mode,
                             threads, export_candidates=False)
        annotate(result, nomination)
        if sum(r['type'] == 'NNI' for r in result['candidates']) != (
                compact_edges if mode == 'compact_single' else 2*(len(labels)-3)):
            raise AssertionError('NNI lost during topology deduplication')
        result.update(mode=mode, generation_seconds=nomination['generation_seconds'],
                      expected_nni_candidates=compact_edges if mode == 'compact_single' else 2*(len(labels)-3),
                      spr_slots=spr_slots, candidate_export='Patches only; no per-candidate tree serialization',
                      timing_scope='Cached DNA alignment and DNJ tree; NOT FASTA-to-tree')
        (folder/mode/'inference.json').write_text(json.dumps(result, indent=2)+'\n')
        results[mode] = dict(candidates=result['unique_candidates'],
                            accepted=len(result['accepted_candidate_ids']), tree=result['tree'],
                            fitting_seconds=result['fit_seconds'], inference_seconds=result['inference_seconds'])
        print(json.dumps(dict(mode=mode, **results[mode])), flush=True)
    summary = dict(results=results, reference_used=False, production_defaults_unchanged=True,
                   seconds_including_both_arms=time.perf_counter()-start,
                   generation_seconds=nomination['generation_seconds'])
    (folder/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--alignment', type=Path, required=True)
    p.add_argument('--initial', type=Path, required=True)
    p.add_argument('--configuration', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--threads', type=int, default=128)
    p.add_argument('--compact-edges', type=int, default=24)
    p.add_argument('--spr-slots', type=int, default=16)
    args = p.parse_args()
    config = json.loads(args.configuration.read_text())
    labels, sequences = read_alignment(args.alignment)
    result = run(labels, sequences, config['marker_ranges'], config['split'], args.initial,
                 args.output, threads=args.threads, compact_edges=args.compact_edges, spr_slots=args.spr_slots)
    paths = [args.alignment, args.initial, args.configuration,
             Path(__file__), Path(__file__).with_name('marker_pooled.py')]
    result['sha256'] = {}
    for path in paths:
        with path.open('rb') as stream:
            result['sha256'][str(path.resolve())] = hashlib.file_digest(stream, 'sha256').hexdigest()
    (args.output/'summary.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
