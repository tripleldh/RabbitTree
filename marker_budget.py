"""Experimental fixed-budget NNI nomination and protected wide B control.

Only DNA and the current complete tree enter nomination. No cached candidate
lists, reference tree, classification labels or evaluation scores are inputs.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import time

from dna_distance import read_alignment
from marker_pooled import infer_fixed, split_sequences
from marker_spr import load_graph
from _marker_refine import nominate_nni, nominate_spr


def generate(labels, sequences, ranges, split, initial, threads=128, legacy_budget=0):
    started = time.perf_counter()
    a, _, _, _, pi = split_sequences(sequences, ranges, split)
    leaves, edges = load_graph(initial, labels)
    nni = nominate_nni(a, leaves, edges, pi, threads, legacy_budget)
    counts = Counter(''.join(sequences).upper())
    total = sum(counts[c] for c in 'ACGT')
    all_pi = [(counts[c]+.5)/(total+2) for c in 'ACGT']
    # Same all-marker short-SPR prescreen/64 mixed shortlist as wide B, but no
    # unwanted all-marker full fits or topology changes during nomination.
    spr = nominate_spr(sequences, leaves, edges, all_pi, threads, 64, 3)
    assert spr['fully_scored_candidates'] == 0
    rows = [dict(descriptor=[1, r['cut_edge'], r['attachment_node'], r['target_edge']],
                 prescreen_gain=r['prescreen_gain'])
            for r in spr['candidates'] if r['type'] == 'SPR']
    return dict(nni=nni, spr=rows, spr_metrics={k:v for k,v in spr.items()
                if k not in ('edges', 'candidates')}, generation_seconds=time.perf_counter()-started,
                reference_used=False, legacy_budget=legacy_budget,
                rule='A-marker central-edge score ranks edges; ALL-marker short-SPR prescreen unchanged')


def specifications(nomination, mode, budget=64, spr_slots=16):
    if mode == 'wide':
        if nomination['legacy_budget'] != 64:
            raise ValueError('Wide B needs the archived 64-edge winner policy')
        return ([[0, r['edge_id'], r['alternative'], 0] for r in nomination['nni']['legacy_winners']]
                + [r['descriptor'] for r in nomination['spr']])
    if mode not in ('single', 'paired') or budget <= spr_slots or spr_slots < 0 or (budget-spr_slots) % 2:
        raise ValueError('Fixed nonnegative SPR slots and positive even NNI slots required')
    if len(nomination['spr']) < spr_slots:
        raise ValueError('Too few SPR candidates for frozen quota; do not silently change the comparison')
    count = budget-spr_slots
    rows = nomination['nni']['edges'][:count if mode == 'single' else count//2]
    if len(rows) != (count if mode == 'single' else count//2):
        raise ValueError('Too few internal edges for frozen quota')
    specs = [[0, r['edge_id'], alt, 0] for r in rows
             for alt in ((r['preferred_alternative'],) if mode == 'single' else (1, 2))]
    specs += [r['descriptor'] for r in nomination['spr'][:spr_slots]]
    assert len(specs) == budget and len(set(map(tuple, specs))) == budget
    return specs


def run(labels, sequences, ranges, split, initial, folder, mode, threads=128,
        budget=64, spr_slots=16):
    started = time.perf_counter()
    nomination = generate(labels, sequences, ranges, split, initial, threads, 64 if mode == 'wide' else 0)
    specs = specifications(nomination, mode, budget, spr_slots)
    result = infer_fixed(labels, sequences, ranges, split, initial, specs, folder, threads)
    result.update(mode=mode, generation=nomination,
                  cached_alignment_to_tree_seconds=time.perf_counter()-started,
                  inference_including_generation_seconds=nomination['generation_seconds']+result['inference_seconds'],
                  fine_scored_alternatives=len(specs), spr_slots=(len(specs)-64 if mode == 'wide' else spr_slots),
                  timing_scope='Fresh candidate generation + pooled fitting/selection + complete tree output from alignment; '
                               'FASTA processing is timed separately by the enclosing end-to-end command')
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--alignment', type=Path, required=True)
    p.add_argument('--initial', type=Path, required=True)
    p.add_argument('--configuration', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--mode', choices=('single', 'paired', 'wide'), required=True)
    p.add_argument('--threads', type=int, default=128)
    args = p.parse_args()
    config = json.loads(args.configuration.read_text())
    labels, sequences = read_alignment(args.alignment)
    result = run(labels, sequences, config['marker_ranges'], config['split'], args.initial,
                 args.output, args.mode, args.threads)
    (args.output/'inference.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(mode=args.mode, candidates=result['unique_candidates'],
                         seconds=result['cached_alignment_to_tree_seconds'], tree=result['tree'])), flush=True)


if __name__ == '__main__':
    main()
