"""Opt-in 31-marker phase12 FASTA-to-tree pipeline plus protected wide B.

Every run performs fresh extraction/alignment, distances, DNJ, candidate
generation and scoring. The fixed configuration contains marker coordinates
and the previously frozen marker partition ONLY, never sample candidates.
The original marker_pipeline defaults and entry point are unchanged.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'library', 'hmmer', 'dnj', 'configuration', 'output'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--threads', type=int, default=128)
    args = p.parse_args()
    sys.setrecursionlimit(10000)
    started = time.perf_counter()
    args.output.mkdir(exist_ok=False)
    here = Path(__file__).resolve().parent
    frontend = [sys.executable, str(here/'marker_pipeline.py'),
        '--manifest', str(args.manifest), '--library', str(args.library), '--hmmer', str(args.hmmer),
        '--dnj', str(args.dnj), '--output', str(args.output/'pipeline'), '--threads', str(args.threads),
        '--profile-context', '--uniform-posterior', '--dp-memory-gib', '64', '--search-batch', '64',
        '--codon-positions', '12']
    subprocess.run(frontend, check=True)
    front_done = time.perf_counter()
    from dna_distance import read_alignment
    from marker_budget import run
    configuration = json.loads(args.configuration.read_text())
    if set(configuration) != {'marker_ranges', 'split'}:
        raise ValueError('Only marker coordinates and marker partition are allowed')
    labels, sequences = read_alignment(args.output/'pipeline/selected_markers.fna')
    refinement = run(labels, sequences, configuration['marker_ranges'], configuration['split'],
                     args.output/'pipeline/tree.nwk', args.output/'refinement', 'wide', args.threads)
    shutil.copy2(refinement['tree'], args.output/'tree.nwk')
    ended = time.perf_counter()
    metrics = dict(fasta_to_tree_seconds=ended-started, frontend_wall_seconds=front_done-started,
                   refinement_and_output_seconds=ended-front_done,
                   frontend=json.loads((args.output/'pipeline/metrics.json').read_text()),
                   inference_including_candidate_generation_seconds=refinement['inference_including_generation_seconds'],
                   candidate_count=refinement['unique_candidates'], full_input_leaves=len(labels),
                   threads=args.threads, fresh_candidates=True, cached_test_inputs_used=False,
                   reference_tree_used=False, production_defaults_unchanged=True,
                   includes_diagnostic_exports=True,
                   note='Wall time from FASTA entry to complete output tree. Includes child startup and frontend audit '
                        'exports, fresh candidate generation, proposal/check fitting, complete-tree rollback and output.')
    (args.output/'refinement/inference.json').write_text(json.dumps(refinement, indent=2)+'\n')
    (args.output/'metrics.json').write_text(json.dumps(metrics, indent=2)+'\n')
    print(json.dumps(metrics), flush=True)


if __name__ == '__main__':
    main()
