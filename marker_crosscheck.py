"""Single-round marker-held-out NNI experiment; not a RabbitTree default.

All leaves stay in both arms. Candidate topology, branch fitting and nucleotide
frequencies use proposal markers only. Checking markers do not fit parameters.
The common initial DNJ tree did use all markers, so this is a conditional
validation experiment, not a claim of completely independent cross-validation.
"""
from collections import Counter
from pathlib import Path
import sys
import time

import dendropy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent/'_build'))
from _marker_refine import crosscheck


def validate_ranges(ranges, width):
    previous, names = 0, set()
    for r in ranges:
        if r['gene'] in names or r['start'] != previous or not (r['start'] < r['stop'] <= width):
            raise ValueError('Unique, consecutive nonempty marker ranges required')
        names.add(r['gene'])
        previous = r['stop']
    if previous != width:
        raise ValueError('Marker ranges do not cover the entire selected alignment')


def balanced_marker_split(sequences, ranges):
    """Greedy two-way balance of per-leaf effective bases and total columns.

    Uses DNA observations only, not taxonomy, a reference tree, or a quality
    score. Once learned on a development alignment, freeze the gene lists for
    other panels. Markers are atomic; adjacent codon sites never cross folds.
    """
    width = len(sequences[0])
    validate_ranges(ranges, width)
    if any(len(s) != width for s in sequences):
        raise ValueError('Equal-length rows required')
    observations = np.array([[sum(c in 'ACGT' for c in s[r['start']:r['stop']].upper())
                              for r in ranges] for s in sequences], dtype=np.int64)
    per_leaf_total = np.maximum(observations.sum(axis=1), 1)
    vectors = [np.r_[observations[:,i]/per_leaf_total,
                     (r['stop']-r['start'])/width] for i,r in enumerate(ranges)]
    order = sorted(range(len(ranges)), key=lambda i: (-int(observations[:,i].sum()), ranges[i]['gene']))
    imbalance = np.zeros(len(sequences)+1)
    folds = [[], []]
    for i in order:
        a = np.dot(imbalance+vectors[i], imbalance+vectors[i])
        b = np.dot(imbalance-vectors[i], imbalance-vectors[i])
        side = 0 if a <= b else 1
        folds[side].append(ranges[i]['gene'])
        imbalance += vectors[i] if side == 0 else -vectors[i]
    if min(map(len, folds)) < 2:
        raise ValueError('Both partitions need at least two markers')
    return dict(propose=sorted(folds[0]), check=sorted(folds[1]),
                rule='Greedy balance of per-leaf effective-base fractions plus total column fraction; '
                     'descending observed bases, then gene name; ties to proposal fold',
                observations_by_marker={r['gene']:int(observations[:,i].sum()) for i,r in enumerate(ranges)})


def crosscheck_trees(labels, sequences, ranges, split, initial, output_dir, threads=128, budget=64):
    started = time.perf_counter()
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=False)
    width = len(sequences[0])
    validate_ranges(ranges, width)
    all_genes = {r['gene'] for r in ranges}
    a, b = set(split['propose']), set(split['check'])
    if a & b or a | b != all_genes or len(a) < 2 or len(b) < 2:
        raise ValueError('Disjoint complete marker partition required')
    def extract(wanted):
        selected = [r for r in ranges if r['gene'] in wanted]
        rows = [''.join(s[r['start']:r['stop']] for r in selected) for s in sequences]
        marker_ids = [i for i,r in enumerate(selected) for _ in range(r['stop']-r['start'])]
        return rows, marker_ids, [r['gene'] for r in selected]
    seq_a, _, genes_a = extract(a)
    seq_b, ids_b, genes_b = extract(b)
    counts = Counter(''.join(seq_a).upper())
    total = sum(counts[c] for c in 'ACGT')
    if not total:
        raise ValueError('No observed proposal DNA')
    pi = [(counts[c]+.5)/(total+2) for c in 'ACGT']
    tree = dendropy.Tree.get(path=str(initial), schema='newick', preserve_underscores=True,
                            rooting='force-unrooted')
    tree.deroot()
    tree.suppress_unifurcations()
    found = [n.taxon.label for n in tree.leaf_node_iter()]
    if len(set(labels)) != len(labels) or Counter(found) != Counter(labels):
        raise ValueError('Initial tree and alignment leaves differ')
    nodes = list(tree.preorder_node_iter())
    node_ids = {n:i for i,n in enumerate(nodes)}
    lookup = {label:i for i,label in enumerate(labels)}
    leaves = [lookup[n.taxon.label] if n.is_leaf() else -1 for n in nodes]
    edges = [(node_ids[n.parent_node],node_ids[n],float(n.edge_length or 0))
             for n in nodes if n.parent_node is not None]
    result = crosscheck(seq_a, seq_b, leaves, edges, pi, ids_b, len(genes_b), threads, budget)
    for name, arm in result['arms'].items():
        adj = [[] for _ in nodes]
        for u,v,t in arm.pop('edges'):
            adj[u].append((v,t)); adj[v].append((u,t))
        root = next(i for i,x in enumerate(leaves) if x < 0)
        rebuilt = [dendropy.Node() for _ in nodes]
        for i,leaf in enumerate(leaves):
            if leaf >= 0:
                rebuilt[i].taxon = dendropy.Taxon(label=labels[leaf])
        stack = [(root,-1)]
        while stack:
            u,parent = stack.pop()
            for v,t in adj[u]:
                if v != parent:
                    rebuilt[v].edge_length=t
                    rebuilt[u].add_child(rebuilt[v])
                    stack.append((v,u))
        output = output_dir/(name+'.nwk')
        inferred = dendropy.Tree(seed_node=rebuilt[root], is_rooted=False)
        inferred.write(path=str(output), schema='newick', suppress_rooting=True, unquoted_underscores=True)
        check_tree = dendropy.Tree.get(path=str(output), schema='newick', preserve_underscores=True)
        assert Counter(n.taxon.label for n in check_tree.leaf_node_iter()) == Counter(labels)
        arm['tree'] = str(output)
    result.update(wall_seconds=time.perf_counter()-started, threads=threads, candidate_budget=budget,
                  propose_markers=genes_a, check_markers=genes_b, frequencies_from_propose_only=pi,
                  reference_used=False, leaves=len(labels), production_defaults_unchanged=True,
                  timing_scope='Cached alignment and starting tree; includes BOTH diagnostic arms, not FASTA-to-tree')
    return result
