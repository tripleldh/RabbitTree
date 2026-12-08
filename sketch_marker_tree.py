"""High-accuracy RabbitTree route that keeps the Sketch architecture.

  FASTA -> BinDash Sketch -> threshold groups (one representative per group)
        -> group subtrees from within-group distances (shared flank positions)
        -> [--group-refine, experimental] DNA likelihood refinement of every
           group subtree on its varying shared flank columns
        -> DNJ over the representatives from amino-acid marker distances
        -> native LG+Gamma4 likelihood refinement of the representative tree
        -> group subtrees hung back at their representatives

The Sketch stage always runs first and decides the grouping, the
representatives and the route:

* one Sketch group (all assemblies within the grouping threshold, e.g. one
  species): the group subtree is the whole tree; no marker is extracted.
* two Sketch groups: the two representatives form a cherry; everything is
  Sketch distances (a marker tree of two lineages has nothing to resolve).
* several Sketch groups: the 31 bacterial markers are extracted for the
  representatives only (group members get their position from the group
  subtree), translated to amino acids, and used for the representative tree.
  Marker extraction and likelihood work therefore follow the number of Sketch
  groups, not the number of assemblies. Marker extraction starts as soon as
  the groups are known and overlaps the construction of the group subtrees.

No reference tree or taxonomy is read and no external likelihood program is
used. `metrics.json` records FASTA-to-tree wall time; the Sketch-group stage
and the marker front end overlap, so their stage times do not add up to it.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from group_graft import graft_groups, read_group_trees  # noqa: E402


def spawn(command, log, threads):
    env = {**os.environ, 'OMP_NUM_THREADS': str(threads), 'OPENBLAS_NUM_THREADS': '1'}
    stream = open(log, 'w')
    return subprocess.Popen([str(x) for x in command], stdout=stream, stderr=subprocess.STDOUT, env=env), stream


def finish(process, stream, name, log):
    code = process.wait()
    stream.close()
    if code:
        raise RuntimeError(f'{name} exited with status {code}. See {log}')


def run(command, log, threads):
    process, stream = spawn(command, log, threads)
    finish(process, stream, str(command[0]), log)


def read_groups(path):
    rows = [line.rstrip('\n').split('\t') for line in open(path)][1:]
    return [r[1] for r in rows], [int(r[2]) for r in rows], [r[3] == '1' for r in rows]


def representative_manifest(manifest, taxa, is_representative, output):
    """Manifest of the representatives (manifest order, absolute paths)."""
    with open(manifest) as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if [r['taxon'] for r in rows] != taxa:
        raise ValueError('Sketch groups do not follow the manifest order')
    base = Path(manifest).resolve().parent
    with open(output, 'w') as stream:
        stream.write('taxon\tpath\n')
        for row, keep in zip(rows, is_representative):
            if keep:
                stream.write(f"{row['taxon']}\t{(base/row['path']).resolve()}\n")


def refine_groups(out, ml_refine, threads, minimum_columns=64):
    """Likelihood refinement of every group subtree on the varying core columns of its members.

    Reads groups/group_refine.tsv written by `rabbittree --group-alignments 1` and
    writes groups/group_trees_refined.tsv (same format as group_trees.tsv). Groups with
    fewer than `minimum_columns` varying columns, or whose refinement fails, keep their
    DNJ subtree; failures are reported, never silent.
    """
    groups = out/'groups'
    trees = [line.rstrip('\n').split('\t') for line in open(groups/'group_trees.tsv')]
    header, trees = trees[0], trees[1:]
    table = groups/'group_refine.tsv'
    jobs = []
    if table.exists():
        for row in [line.rstrip('\n').split('\t') for line in open(table)][1:]:
            group, rep, members, columns, variable, used = row[0], row[1], int(row[2]), int(row[3]), int(row[4]), int(row[5])
            if used >= minimum_columns:
                jobs.append(dict(group=group, rep=rep, members=members, constant=(columns - variable)*used/variable,
                                 cost=members*used, need=max(1, min(32, math.ceil(members*used/2e6)))))
    jobs.sort(key=lambda j: -j['cost'])
    refined = {}
    failures = []
    gain = 0.0
    lock = threading.Condition()
    free = [threads]
    errors = []

    def work(job):
        nonlocal gain
        stem = groups/'groups'/f"g{job['group']}"
        try:
            start = Path(str(stem) + '.start.nwk')
            start.write_text(by_rep_tree[job['rep']] + ';\n')
            command = [ml_refine, '--alignment', str(stem) + '.fna', '--type', 'dna', '--tree', start,
                       '--output', str(stem) + '.ml.nwk', '--report', str(stem) + '.ml.json',
                       '--threads', job['need'], '--constant-sites', repr(job['constant'])]
            if Path(str(stem) + '.outside').exists():
                command += ['--outside', str(stem) + '.outside']
            result = subprocess.run([str(x) for x in command], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                                    env={**os.environ, 'OMP_NUM_THREADS': str(job['need'])})
            if result.returncode:
                raise RuntimeError(result.stderr.strip().split('\n')[-1])
            text = Path(str(stem) + '.ml.nwk').read_text().strip()
            report = json.loads(Path(str(stem) + '.ml.json').read_text())
            with lock:
                refined[job['rep']] = text.rstrip(';')
                gain += report['final_log_likelihood'] - report['start_log_likelihood_fitted_model']
            for suffix in ('.start.nwk', '.ml.nwk', '.ml.json', '.fna', '.outside'):
                Path(str(stem) + suffix).unlink(missing_ok=True)
        except Exception as error:  # keep the DNJ subtree, say so
            with lock:
                failures.append(dict(representative=job['rep'], error=str(error)[:200]))
        finally:
            with lock:
                free[0] += job['need']
                lock.notify_all()

    by_rep_tree = {row[0]: row[2].rstrip(';') for row in trees}
    began = time.perf_counter()
    workers = []
    for job in jobs:
        job['need'] = min(job['need'], threads)
        with lock:
            while free[0] < job['need']:
                lock.wait()
            free[0] -= job['need']
        worker = threading.Thread(target=work, args=(job,))
        worker.start()
        workers.append(worker)
    for worker in workers:
        worker.join()
    with open(groups/'group_trees_refined.tsv', 'w') as stream:
        stream.write('\t'.join(header) + '\n')
        for rep, size, newick in trees:
            stream.write(f"{rep}\t{size}\t{refined.get(rep, newick.rstrip(';'))};\n")
    return dict(groups_refined=len(refined), groups_not_refined=len(trees) - len(refined), refine_failures=failures,
                total_log_likelihood_gain=gain, seconds=time.perf_counter() - began, started=began)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--manifest', type=Path, required=True, help='TSV with taxon and absolute path columns')
    p.add_argument('--output', type=Path, required=True, help='New output directory')
    p.add_argument('--dnj', required=True, help='CCPhylo executable')
    p.add_argument('--hmmer', type=Path, help='HMMER bin directory (needed when there are several Sketch groups)')
    p.add_argument('--threads', type=int, default=128)
    p.add_argument('--dp-memory-gib', type=float, default=24,
                   help='Estimated working sets of concurrent profile searches and alignments. The widest profiles are '
                        'limited by memory traffic rather than cores, so a larger budget mostly adds resident memory')
    p.add_argument('--marker-search', choices=('nhmmer', 'native'), default='nhmmer',
                   help='Profile search of the markers: nhmmer, or the banded profile alignment built into the marker scan '
                        '(no HMMER needed unless --marker-alignment hmmalign)')
    p.add_argument('--marker-options', default='', help='Further marker_pipeline.py arguments, as one string (diagnostics)')
    p.add_argument('--marker-alignment', choices=('search', 'hmmalign'), default='search',
                   help='Profile alignment of the marker calls: as the profile search aligned its hits (default), or realigned by hmmalign')
    p.add_argument('--refine-threads', type=int, default=0, help='Default: min(threads, 64)')
    p.add_argument('--spr-radius', type=int, default=4, help='Radius-limited SPR after NNI convergence (0 = NNI only)')
    p.add_argument('--spr-rounds', type=int, default=8)
    p.add_argument('--no-refine', action='store_true', help='Stop after the representative DNJ and grafting')
    p.add_argument('--group-refine', action='store_true',
                   help='Experimental: GTR+Gamma4 refinement of every Sketch group subtree (four or more members) on the '
                        'varying shared flank columns. Off by default; see README for its measured effect')
    p.add_argument('--route', choices=('auto', 'sketch'), default='auto',
                   help='sketch: no markers, Mash distances between representatives (control)')
    p.add_argument('--rabbittree', type=Path, default=HERE/'rabbittree')
    p.add_argument('--ml-refine', type=Path, default=HERE/'rabbittree-ml-refine')
    args = p.parse_args()
    if args.threads < 1:
        p.error('--threads must be positive')
    refine_threads = args.refine_threads or min(args.threads, 64)
    started = time.perf_counter()
    stages = {}
    out = args.output
    out.mkdir(exist_ok=False)
    sketch = [args.rabbittree, '--samples', args.manifest, '--dnj', args.dnj, '--threads', args.threads,
              '--group-resolution', 'flanks-core']
    metrics = dict(threads=args.threads, reference_tree_used=False, external_likelihood_program=False)

    def mark(name, begin):
        stages[name] = dict(start=begin - started, seconds=time.perf_counter() - begin)

    if args.route == 'sketch':
        begin = time.perf_counter()
        run(sketch + ['--output', out/'sketch'], out/'sketch.log', args.threads)
        mark('sketch_hierarchical_tree', begin)
        summary = json.loads((out/'sketch/summary.json').read_text())
        final = out/'sketch/tree.nwk'
        metrics.update(route='sketch_only', leaves=summary['validated_leaves'], sketch_groups=summary['sketch_groups'])
    else:
        begin = time.perf_counter()
        groups_process, groups_stream = spawn(
            sketch + ['--stage', 'groups', '--output', out/'groups'] + (['--group-alignments', '1'] if args.group_refine else []),
            out/'groups.log', args.threads)
        components = out/'groups/components.tsv'
        while not components.exists() and groups_process.poll() is None:
            time.sleep(0.02)
        taxa, group_of, representative = read_groups(components) if components.exists() else ([], [], [])
        group_count = max(group_of) + 1 if group_of else 0
        markers_process = None
        if group_count > 2:
            if args.hmmer is None and (args.marker_search == 'nhmmer' or args.marker_alignment == 'hmmalign'):
                groups_process.kill()
                raise SystemExit('--hmmer is required: the input spans several Sketch groups')
            marker_begin = time.perf_counter()
            representative_manifest(args.manifest, taxa, representative, out/'representatives.tsv')
            markers_process, markers_stream = spawn(
                [sys.executable, HERE/'marker_pipeline.py', '--manifest', out/'representatives.tsv',
                 '--search', args.marker_search] + ([] if args.hmmer is None else ['--hmmer', args.hmmer]) + [
                 '--dnj', args.dnj, '--output', out/'pipeline', '--threads', args.threads, '--markers-only',
                 '--profile-context', '--uniform-posterior', '--dp-memory-gib', args.dp_memory_gib,
                 '--codon-positions', '12', '--alignment', args.marker_alignment] + args.marker_options.split(),
                out/'markers.log', args.threads)
        finish(groups_process, groups_stream, 'rabbittree --stage groups', out/'groups.log')
        mark('sketch_groups_and_group_subtrees', begin)
        grouping = json.loads((out/'groups/summary.json').read_text())
        metrics.update(leaves=grouping['validated_leaves'], sketch_groups=grouping['sketch_groups'],
                       groups_with_subtrees=grouping['groups_with_subtrees'], largest_group=grouping['largest_group'])
        group_refinement, refine_thread = {}, None
        if group_count != 2 and args.group_refine:
            # Overlaps the marker front end when there are several groups.
            refine_thread = threading.Thread(target=lambda: group_refinement.update(refine_groups(out, args.ml_refine, args.threads)))
            refine_thread.start()

        def join_group_refinement():
            if refine_thread is None:
                return None
            refine_thread.join()
            stages['group_likelihood_refinement'] = dict(start=group_refinement.pop('started') - started,
                                                         seconds=group_refinement.pop('seconds'))
            metrics['group_refinement'] = dict(group_refinement)
            if group_refinement['refine_failures']:
                print(f"warning: {len(group_refinement['refine_failures'])} group refinements failed; DNJ subtrees kept", file=sys.stderr)
            return out/'groups/group_trees_refined.tsv'

        if group_count == 1:
            refined_groups = join_group_refinement()
            final = out/'groups/tree.nwk'
            if refined_groups is not None:
                text = read_group_trees(refined_groups)
                (out/'groups/tree_refined.nwk').write_text(next(iter(text.values()))[1] + ';\n')
                final = out/'groups/tree_refined.nwk'
            metrics.update(route='single_sketch_group')
        elif group_count == 2:
            begin = time.perf_counter()
            run(sketch + ['--output', out/'sketch'], out/'sketch.log', args.threads)
            mark('two_sketch_groups_tree', begin)
            final = out/'sketch/tree.nwk'
            metrics.update(route='two_sketch_groups')
        else:
            # The alignment is complete once the marker stage announces it;
            # its audit records are still being written and are awaited below.
            ready = out/'pipeline/markers.ready'
            while not ready.exists() and markers_process.poll() is None:
                time.sleep(0.02)
            if not ready.exists():
                finish(markers_process, markers_stream, 'marker_pipeline', out/'markers.log')
                raise RuntimeError(f"marker_pipeline ended without an alignment. See {out/'markers.log'}")
            mark('marker_extraction_and_codon_alignment_of_representatives', marker_begin)
            begin = time.perf_counter()
            from marker_protein import translate
            protein = out/'protein_markers.faa'
            translation = translate(out/'pipeline/markers.fna', out/'pipeline/phase_mask.npy', protein)
            mark('translation', begin)
            begin = time.perf_counter()
            run([args.rabbittree, '--samples', args.manifest, '--dnj', args.dnj, '--threads', args.threads,
                 '--group-resolution', 'flanks-core', '--stage', 'backbone', '--components-file', components,
                 '--evidence-alignment', protein, '--evidence-type', 'protein', '--output', out/'backbone'],
                out/'backbone.log', args.threads)
            mark('representative_protein_dnj', begin)
            tree = out/'backbone/backbone.nwk'
            metrics.update(route='sketch_groups_protein_markers', protein_alignment=translation,
                           representatives=sum(representative))
            if not args.no_refine and sum(representative) >= 4:
                begin = time.perf_counter()
                command = [args.ml_refine, '--alignment', protein, '--type', 'protein', '--tree', tree,
                           '--output', out/'refined.nwk', '--report', out/'refine.json', '--threads', refine_threads,
                           '--checkpoint-tree', out/'refined_nni.nwk']
                if args.spr_radius > 0:
                    command += ['--spr-radius', args.spr_radius, '--spr-rounds', args.spr_rounds]
                run(command, out/'refine.log', refine_threads)
                mark('native_lg_gamma_refinement_of_representatives', begin)
                tree = out/'refined.nwk'
                report = json.loads((out/'refine.json').read_text())
                metrics.update(refine_threads=refine_threads, refine_log_likelihood=report['final_log_likelihood'],
                               refine_nni_log_likelihood=report['nni_stage_log_likelihood'],
                               refine_nni_accepted=report['nni_accepted'], refine_spr_accepted=report['spr_accepted'])
            refined_groups = join_group_refinement()
            begin = time.perf_counter()
            groups = read_group_trees(refined_groups or out/'groups/group_trees.tsv')
            text, grafted = graft_groups(tree.read_text(), groups)
            (out/'grafted.nwk').write_text(text if text.endswith('\n') else text + '\n')
            if (out/'refined_nni.nwk').exists():  # the NNI-stage tree of the same run, for paired comparison
                nni_text, _ = graft_groups((out/'refined_nni.nwk').read_text(), groups)
                (out/'tree_nni_stage.nwk').write_text(nni_text if nni_text.endswith('\n') else nni_text + '\n')
            mark('graft_group_subtrees', begin)
            metrics.update(grafted_groups=grafted)
            final = out/'grafted.nwk'
            finish(markers_process, markers_stream, 'marker_pipeline', out/'markers.log')
    temporary = out/'tree.nwk.tmp'
    shutil.copy2(final, temporary)
    temporary.replace(out/'tree.nwk')
    metrics.update(fasta_to_tree_seconds=time.perf_counter() - started, stages=stages)
    (out/'metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
    print(json.dumps(metrics), flush=True)


if __name__ == '__main__':
    main()
