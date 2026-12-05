"""Build a complete DNA tree with the 31-marker RabbitTree B workflow.

Every run performs fresh extraction/alignment, distances, DNJ, candidate
generation and scoring. The two marker groups are fixed across cohorts.
Column offsets are obtained from the current library's CDS phase mask.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


# Family membership was frozen before evaluating additional assembly cohorts.
PROPOSAL_FAMILIES = 'dnaG infC rplB rplC rplF rplL rplM rplN rplS rpoB rpsB rpsC rpsI rpsS smpB'.split()
CHECK_FAMILIES = 'frr nusA pgk pyrG rplA rplD rplE rplK rplP rplT rpmA rpsE rpsJ rpsK rpsM tsf'.split()


def default_configuration(summary):
    if summary['positions'] != [1, 2] or summary['retain_unmapped']:
        raise ValueError('B requires reliable first and second codon positions')
    ranges = []
    start = 0
    for marker in summary['markers']:
        width = marker['phase12']
        if width <= 0:
            raise ValueError(f"No phase 1/2 columns for {marker['gene']}")
        ranges.append(dict(gene=marker['gene'], start=start, stop=start + width))
        start += width
    genes = [row['gene'] for row in ranges]
    if sorted(genes) != sorted(PROPOSAL_FAMILIES + CHECK_FAMILIES):
        raise ValueError('The default B partition requires the fixed 31 marker families')
    if start != summary['selected_columns']:
        raise ValueError('Marker ranges do not cover the selected DNA columns')
    return dict(marker_ranges=ranges, split=dict(propose=PROPOSAL_FAMILIES, check=CHECK_FAMILIES))


def run_iqtree_fast(executable, alignment, starting_tree, labels, folder, threads):
    """Search the fixed 31-marker DNA alignment from the complete B tree."""
    import dendropy

    folder.mkdir()
    workers = min(32, threads)
    prefix = folder/'iq'
    log = folder/'stdout.log'
    command = [executable, '-s', str(alignment), '--seqtype', 'DNA', '-t', str(starting_tree),
               '-m', 'GTR+G4', '--fast', '--keep-ident', '--seed', '42',
               '-T', str(workers), '--prefix', str(prefix)]
    started = time.perf_counter()
    with log.open('x') as stream:
        result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT,
                                env={**os.environ, 'OMP_NUM_THREADS': str(workers), 'OPENBLAS_NUM_THREADS': '1'})
    if result.returncode:
        raise RuntimeError(f'IQ-TREE exited with status {result.returncode}. See {log}')
    final = prefix.with_suffix('.treefile')
    inferred = dendropy.Tree.get(path=str(final), schema='newick', rooting='force-unrooted',
                                 preserve_underscores=True)
    if Counter(n.taxon.label for n in inferred.leaf_node_iter()) != Counter(labels):
        raise ValueError(f'IQ-TREE output has a different leaf set from the B tree: {final}')
    return final, dict(model='GTR+G4', seed=42, threads=workers, seconds=time.perf_counter()-started,
                       command=command, log=str(log), starting_tree=str(starting_tree))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'hmmer', 'dnj', 'output'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--library', type=Path, help='Override the bundled 31-marker bacterial DNA library')
    p.add_argument('--configuration', type=Path,
                   help='Optional JSON with marker_ranges and split for replaying a saved configuration')
    p.add_argument('--iqtree-fast', metavar='EXECUTABLE',
                   help='Refine the B tree using IQ-TREE fast GTR+G4 search on the same DNA alignment')
    p.add_argument('--marker-quartets', action='store_true',
                   help='Use the 31 individual DNA marker trees to choose compatible B/fast splits (experimental)')
    p.add_argument('--threads', type=int, default=128)
    args = p.parse_args()
    if args.threads < 1:
        p.error('--threads must be positive')
    if args.marker_quartets and args.iqtree_fast is None:
        p.error('--marker-quartets requires --iqtree-fast EXECUTABLE')
    iqtree = None
    if args.iqtree_fast is not None:
        iqtree = shutil.which(args.iqtree_fast)
        if iqtree is None:
            p.error(f'IQ-TREE executable not found or not executable: {args.iqtree_fast}')
    sys.setrecursionlimit(10000)
    started = time.perf_counter()
    args.output.mkdir(exist_ok=False)
    here = Path(__file__).resolve().parent
    frontend = [sys.executable, str(here/'marker_pipeline.py'),
        '--manifest', str(args.manifest), '--hmmer', str(args.hmmer),
        '--dnj', str(args.dnj), '--output', str(args.output/'pipeline'), '--threads', str(args.threads),
        '--profile-context', '--uniform-posterior', '--dp-memory-gib', '64', '--search-batch', '64',
        '--codon-positions', '12']
    if args.library is not None:
        frontend.extend(['--library', str(args.library)])
    subprocess.run(frontend, check=True)
    front_done = time.perf_counter()
    from dna_distance import read_alignment
    from marker_budget import run
    if args.configuration is None:
        configuration = default_configuration(json.loads((args.output/'pipeline/phase_summary.json').read_text()))
    else:
        configuration = json.loads(args.configuration.read_text())
    if set(configuration) != {'marker_ranges', 'split'}:
        raise ValueError('Only marker coordinates and marker partition are allowed')
    alignment = args.output/'pipeline/selected_markers.fna'
    labels, sequences = read_alignment(alignment)
    refinement = run(labels, sequences, configuration['marker_ranges'], configuration['split'],
                     args.output/'pipeline/tree.nwk', args.output/'refinement', 'wide', args.threads)
    final = Path(refinement['tree'])
    b_done = time.perf_counter()
    fast_metrics = None
    quartet_metrics = None
    method = 'B'
    if args.marker_quartets:
        from marker_quartets import refine
        phase = json.loads((args.output/'pipeline/phase_summary.json').read_text())
        final, fast_metrics, quartet_metrics = refine(iqtree, args.dnj, alignment, final, labels, sequences,
                default_configuration(phase)['marker_ranges'], args.output, args.threads, run_iqtree_fast)
        method = 'B+IQ-TREE-fast' if 'fallback' in quartet_metrics else 'B+IQ-TREE-fast+marker-quartets'
    elif iqtree is not None:
        final, fast_metrics = run_iqtree_fast(iqtree, alignment, final, labels, args.output/'iqtree_fast', args.threads)
        method = 'B+IQ-TREE-fast'
    temporary = args.output/'tree.nwk.tmp'
    shutil.copy2(final, temporary)
    temporary.replace(args.output/'tree.nwk')
    ended = time.perf_counter()
    metrics = dict(fasta_to_tree_seconds=ended-started, frontend_wall_seconds=front_done-started,
                   refinement_and_output_seconds=(ended if fast_metrics is None else b_done)-front_done,
                   final_method=method, iqtree_fast=fast_metrics,
                   frontend=json.loads((args.output/'pipeline/metrics.json').read_text()),
                   inference_including_candidate_generation_seconds=refinement['inference_including_generation_seconds'],
                   candidate_count=refinement['unique_candidates'], full_input_leaves=len(labels),
                   threads=args.threads, fresh_candidates=True, cached_test_inputs_used=False,
                   reference_tree_used=False, production_defaults_unchanged=True,
                   partition_source='supplied' if args.configuration else 'frozen_31_families',
                   includes_diagnostic_exports=True,
                   note='Wall time from FASTA entry to complete output tree. Includes child startup and frontend audit '
                        'exports, fresh candidate generation, proposal/check fitting, complete-tree rollback and output.')
    if quartet_metrics is not None:
        metrics['marker_quartets'] = quartet_metrics
    (args.output/'refinement/inference.json').write_text(json.dumps(refinement, indent=2)+'\n')
    (args.output/'metrics.json').write_text(json.dumps(metrics, indent=2)+'\n')
    print(json.dumps(metrics), flush=True)


if __name__ == '__main__':
    main()
