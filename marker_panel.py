"""Coverage-only selection of additional, fixed-coordinate DNA marker families.

No reference topology, taxonomy, nucleotide state, or tree-quality score enters
selection. Tree probes describe the four sides of existing internal edges;
they are not claims that those edges are correct. ACGT *presence* in the same
profile columns is the only evidence used by the coverage selector.
"""
import hashlib
import math

import numpy as np


def stable_rank(value, seed):
    return hashlib.sha256((str(seed) + '\0' + str(value)).encode()).hexdigest()


def balanced_screen(labels, components, allowed, budget=128, seed=20261204):
    """One sample per existing component before selecting a second from any."""
    if len(labels) != len(set(labels)) or len(labels) != len(components):
        raise ValueError('Unique labels and matching components required')
    if budget < 4 or not set(allowed) <= set(labels):
        raise ValueError('Invalid screening budget or eligible labels')
    allowed = set(allowed)
    groups = {}
    for label, group in zip(labels, components):
        if label in allowed:
            groups.setdefault(int(group), []).append(label)
    # Group numbering is arbitrary: use sorted members as the identity.
    groups = sorted(groups.values(), key=lambda xs: stable_rank('|'.join(sorted(xs)), seed))
    groups = [sorted(xs, key=lambda x: stable_rank(x, seed)) for xs in groups]
    answer = []
    for level in range(max(map(len, groups), default=0)):
        for members in groups:
            if level < len(members):
                answer.append(members[level])
                if len(answer) == budget:
                    return answer
    return answer


def four_side_probes(tree, labels, representatives=2, seed=20261204, minimum_side=2):
    """Deterministic four-side probes, invariant to Newick rooting/order.

    The supplied tree is first restricted to all screening leaves. Only binary
    internal edges with enough leaves on EACH side of their four incident
    subtrees are probed. Up to representatives**4 tuples represent each edge.
    """
    if len(set(labels)) != len(labels) or len(labels) < 4 or representatives < 1 or minimum_side < 1:
        raise ValueError('Invalid four-side probe arguments')
    tree = tree.extract_tree_with_taxa_labels(labels, suppress_unifurcations=True)
    tree.deroot(); tree.suppress_unifurcations()
    if sorted(n.taxon.label for n in tree.leaf_node_iter()) != sorted(labels):
        raise ValueError('Screening tree lost or duplicated leaves')
    nodes = list(tree.preorder_node_iter()); lookup = {n:i for i,n in enumerate(nodes)}
    graph = [set() for _ in nodes]
    for node in nodes:
        if node.parent_node is not None:
            a,b = lookup[node],lookup[node.parent_node]
            graph[a].add(b); graph[b].add(a)
    def side(start, blocked):
        todo=[(start,blocked)]; result=[]
        while todo:
            at,parent=todo.pop()
            if nodes[at].is_leaf(): result.append(nodes[at].taxon.label)
            todo.extend((x,at) for x in graph[at] if x != parent)
        return tuple(sorted(result))
    edges=[]
    for a in range(len(nodes)):
        for b in graph[a]:
            if b <= a or len(graph[a]) != 3 or len(graph[b]) != 3: continue
            sides=sorted([side(x,a) for x in graph[a] if x!=b] +
                         [side(x,b) for x in graph[b] if x!=a])
            if min(map(len,sides)) < minimum_side: continue
            edges.append(sides)
    edges.sort()
    from itertools import product
    probes=[]; metadata=[]; index={s:i for i,s in enumerate(labels)}
    for sides in edges:
        selected=[sorted(xs,key=lambda x:stable_rank(x,seed))[:representatives] for xs in sides]
        begin=len(probes)
        probes.extend([index[s] for s in members] for members in product(*selected))
        metadata.append(dict(side_sizes=list(map(len,sides)),representatives=selected,
                             start=begin,stop=len(probes)))
    return np.asarray(probes,dtype=np.int64).reshape(-1,4),metadata


def common_columns(sequences, probes):
    """Count same-column ACGT observations in four leaves; never inspect states."""
    if not sequences or len({len(s) for s in sequences}) != 1:
        raise ValueError('Nonempty rectangular alignment required')
    probes=np.asarray(probes)
    if probes.ndim!=2 or probes.shape[1]!=4 or not np.issubdtype(probes.dtype,np.integer):
        raise ValueError('Four-column integer probes required')
    if (probes<0).any() or (probes>=len(sequences)).any():
        raise ValueError('Probe index out of bounds')
    if len(probes) and (np.diff(np.sort(probes,axis=1),axis=1)==0).any():
        raise ValueError('Four distinct leaves required')
    valid=np.isin(np.asarray([list(s.upper().encode('ascii')) for s in sequences],dtype=np.uint8),list(b'ACGT'))
    result=np.empty(len(probes),dtype=np.int64)
    for begin in range(0,len(probes),128):
        result[begin:begin+128]=valid[probes[begin:begin+128]].all(axis=1).sum(axis=1)
    return result


def select_families(baseline_common, candidate_common, maximum=8,
                    minimum_common=64, minimum_probe_fraction=.10, incompatible=()):
    """Greedy marginal log coverage favors complementing low-evidence probes.

    Eligibility is fixed before choosing families. Each candidate must supply
    >=minimum_common shared phase12 columns in >=minimum_probe_fraction of
    probes. There is no observed-base identity or quality-score optimization.
    """
    base=np.asarray(baseline_common,dtype=np.int64)
    if base.ndim!=1 or not len(base) or (base<0).any() or maximum<1 or minimum_common<1 or not 0<minimum_probe_fraction<=1:
        raise ValueError('Invalid coverage selection arguments')
    coverage={g:np.asarray(x,dtype=np.int64) for g,x in candidate_common.items()}
    if any(x.shape!=base.shape or (x<0).any() for x in coverage.values()):
        raise ValueError('Candidate probe counts must match baseline')
    minimum=math.ceil(minimum_probe_fraction*len(base))
    eligible=sorted(g for g,x in coverage.items() if int((x>=minimum_common).sum())>=minimum)
    conflicts={frozenset(pair) for pair in incompatible}
    selected=[]; steps=[]; total=base.copy()
    while len(selected)<maximum:
        choices=[g for g in eligible if g not in selected and
                 not any(frozenset((g,h)) in conflicts for h in selected)]
        if not choices: break
        gains={g:float(np.log1p(coverage[g]/(1.0+total)).sum()) for g in choices}
        gene=min(choices,key=lambda g:(-gains[g],g))
        if gains[gene]<=0: break
        selected.append(gene);total+=coverage[gene]
        steps.append(dict(gene=gene,marginal_log_coverage=gains[gene],
                          supported_probes=int((coverage[gene]>=minimum_common).sum())))
    return selected,dict(eligible=eligible,steps=steps,probes=len(base),
                         required_probes=minimum,minimum_common=minimum_common,
                         baseline_common_median=float(np.median(base)),
                         final_common_median=float(np.median(total)))
