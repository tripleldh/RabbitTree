"""Experimental, bounded local topology search; never a default pipeline step.

Both arms use all frozen DNA columns. NNI+SPR extends promising NNI locations
by at most a fixed number of internal edges and uses the same final candidate
budget as NNI-only. Its larger prescreen is explicitly measured, not hidden.
"""
from collections import Counter
from pathlib import Path
import sys
import time

import dendropy

sys.path.insert(0, str(Path(__file__).resolve().parent/'_build'))
from _marker_refine import short_spr


def load_graph(path, labels):
    tree = dendropy.Tree.get(path=str(path), schema='newick', preserve_underscores=True,
                            rooting='force-unrooted')
    tree.deroot()
    tree.suppress_unifurcations()
    found = [n.taxon.label for n in tree.leaf_node_iter()]
    if len(set(labels)) != len(labels) or Counter(found) != Counter(labels):
        raise ValueError('Initial tree and alignment leaves differ')
    nodes = list(tree.preorder_node_iter())
    ids = {n:i for i,n in enumerate(nodes)}
    lookup = {label:i for i,label in enumerate(labels)}
    leaves = [lookup[n.taxon.label] if n.is_leaf() else -1 for n in nodes]
    edges = [(ids[n.parent_node], ids[n], float(n.edge_length or 0))
             for n in nodes if n.parent_node is not None]
    return leaves, edges


def patch_edges(original, patch):
    result = list(original)
    seen = set()
    for i,u,v,t in patch:
        if i in seen or not 0 <= i < len(result):
            raise ValueError('Invalid or repeated edge patch')
        seen.add(i)
        result[i] = (u,v,t)
    return result


def export_graph(labels, leaves, edges, path=None):
    adj = [[] for _ in leaves]
    for u,v,t in edges:
        if u == v or not 0 <= min(u,v) or max(u,v) >= len(leaves):
            raise ValueError('Invalid graph edge')
        adj[u].append((v,t));adj[v].append((u,t))
    if len(edges) != len(leaves)-1 or any((len(a) != 1 if leaves[u]>=0 else len(a) < 3)
                                        for u,a in enumerate(adj)):
        raise ValueError('Full unrooted tree required; internal degree must be at least three')
    root = next(i for i,x in enumerate(leaves) if x < 0)
    nodes = [dendropy.Node() for _ in leaves]
    for i,leaf in enumerate(leaves):
        if leaf >= 0:
            nodes[i].taxon = dendropy.Taxon(label=labels[leaf])
    stack,seen = [(root,-1)], {root}
    while stack:
        u,parent = stack.pop()
        for v,t in adj[u]:
            if v == parent:
                continue
            if v in seen:
                raise ValueError('Cycle in candidate tree')
            seen.add(v)
            nodes[v].edge_length = t
            nodes[u].add_child(nodes[v])
            stack.append((v,u))
    if len(seen) != len(leaves):
        raise ValueError('Disconnected candidate tree')
    tree = dendropy.Tree(seed_node=nodes[root], is_rooted=False)
    if Counter(n.taxon.label for n in tree.leaf_node_iter()) != Counter(labels):
        raise ValueError('Output leaf set changed')
    if path is not None:
        tree.write(path=str(path), schema='newick', suppress_rooting=True, unquoted_underscores=True)
    return tree


def refine_tree(labels, sequences, initial, output_dir, *, enable_spr, threads=128,
                budget=64, radius=3):
    start = time.perf_counter()
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=False)
    if len(sequences) != len(labels) or len({len(s) for s in sequences}) != 1:
        raise ValueError('Complete rectangular alignment required')
    counts = Counter(''.join(sequences).upper())
    total = sum(counts[c] for c in 'ACGT')
    if not total:
        raise ValueError('No observed DNA')
    pi = [(counts[c]+.5)/(total+2) for c in 'ACGT']
    leaves, edges = load_graph(initial, labels)
    result = short_spr(sequences, leaves, edges, pi, threads, budget, radius, enable_spr)
    export_graph(labels, leaves, result.pop('edges'), output_dir/'tree.nwk')
    inference_seconds = time.perf_counter()-start
    # Save the 64 shortlisted single moves BEFORE any reference evaluation.
    candidates = output_dir/'candidates'
    candidates.mkdir()
    for row in result['candidates']:
        path = candidates/('%03d.nwk' % row['candidate_id'])
        export_graph(labels, leaves, patch_edges(edges, row['after_patch']), path)
        row['tree'] = str(path)
    result.update(tree=str(output_dir/'tree.nwk'), frequencies=pi,
                  inference_seconds=inference_seconds,
                  diagnostic_candidate_export_seconds=time.perf_counter()-start-inference_seconds,
                  wall_seconds_including_candidate_export=time.perf_counter()-start,
                  leaves=len(labels), columns=len(sequences[0]), threads=threads,
                  candidate_budget=budget, reference_used=False,
                  candidate_trees_are_diagnostics=True, production_defaults_unchanged=True,
                  timing_scope='Cached alignment and DNJ start, NOT FASTA-to-tree')
    return result
