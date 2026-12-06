"""Offline IQ-TREE likelihood audit; never invoked by the FASTA pipeline.

Fit model parameters on a designated training alignment/topology, freeze them
across candidates, fit whole-tree branches on training data, then score held-out
data without fitting. No topology search, bootstrap or reference-guided choices.
"""
import gzip
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

import dendropy


def write_alignment(path, labels, sequences):
    if len(labels) != len(sequences) or len(set(labels)) != len(labels):
        raise ValueError('Unique labels and one sequence per label required')
    if not sequences or len({len(s) for s in sequences}) != 1 or not sequences[0]:
        raise ValueError('Nonempty rectangular alignment required')
    if any(set(s.upper()) - set('ACGTN-?.') for s in sequences):
        raise ValueError('Only DNA and explicit missing observations supported')
    with Path(path).open('x') as out:
        for label, sequence in zip(labels, sequences):
            if not label or any(c.isspace() for c in label):
                raise ValueError('Whitespace in label')
            out.write('>'+label+'\n'+sequence+'\n')


def model_string(kind, frequencies, rates=None, alpha=None):
    pi = list(map(float, frequencies))
    if len(pi) != 4 or any(not math.isfinite(x) or x <= 0 for x in pi):
        raise ValueError('Four positive finite base frequencies required')
    if abs(sum(pi)-1) > 1e-8:
        raise ValueError('Frequencies must sum to one')
    freq = '+F{'+','.join(format(x, '.17g') for x in pi)+'}'
    if kind == 'F81':
        if rates is not None or alpha is not None:
            raise ValueError('F81 audit uses one rate category')
        return 'F81'+freq
    if kind != 'GTR_G4':
        raise ValueError('Unknown audit model')
    if rates is None and alpha is None:
        return 'GTR'+freq+'+G4'
    if rates is None or len(rates) != 6 or any(not math.isfinite(x) or x <= 0 for x in rates):
        raise ValueError('Six positive GTR exchangeabilities required')
    if alpha is None or not math.isfinite(alpha) or alpha <= 0:
        raise ValueError('Positive finite gamma shape required')
    normalized = [x/rates[-1] for x in rates[:-1]]
    return 'GTR{'+','.join(format(x, '.17g') for x in normalized)+'}'+freq+'+G4{'+format(alpha, '.17g')+'}'


def checkpoint_parameters(path):
    with gzip.open(path, 'rt') as handle:
        source = handle.read()
    def field(name):
        found = re.findall(r'^ '+name+r': ([^\n]+)$', source, re.M)
        if len(found) != 1:
            raise ValueError('Expected one checkpoint field: '+name)
        return [float(v.strip()) for v in found[0].split(',')]
    rates = field('rates')
    alpha = field('gamma_shape')
    if len(rates) != 6 or len(alpha) != 1:
        raise ValueError('Unexpected model checkpoint')
    return rates, alpha[0]


def tree_signature(path):
    tree = dendropy.Tree.get(path=str(path), schema='newick', preserve_underscores=True,
                            rooting='force-unrooted')
    tree.deroot()
    labels = [n.taxon.label for n in tree.leaf_node_iter()]
    if len(set(labels)) != len(labels):
        raise ValueError('Repeated tree leaves')
    all_labels = frozenset(labels)
    below, edges = {}, {}
    for node in tree.postorder_node_iter():
        below[node] = (frozenset([node.taxon.label]) if node.is_leaf() else
                       frozenset().union(*(below[c] for c in node.child_node_iter())))
        if node.parent_node is None:
            continue
        a, b = tuple(sorted(below[node])), tuple(sorted(all_labels-below[node]))
        split = min((a,b), key=lambda x: (len(x),x))
        if split in edges:
            raise ValueError('Uncollapsed degree-two node')
        edges[split] = float(node.edge_length or 0)
    return all_labels, edges


def run_fixed(binary, alignment, topology, model, folder, *, fit_branches,
              threads=1, timeout=1800):
    """Run a single fixed topology. Numeric model values remain fixed in IQ-TREE.

    A GTR model without numeric rates/alpha estimates these on this topology;
    callers must explicitly serialize/freeze those before candidate comparison.
    """
    folder = Path(folder)
    folder.mkdir(exist_ok=False)
    prefix = folder/'iqtree'
    command = [str(binary), '-s', str(alignment), '--seqtype', 'DNA',
               '-te', str(topology), '-n', '0', '-m', model, '-T', str(threads),
               '--seed', '42', '--keep-ident', '-keep_empty_seq', '--epsilon', '0.001',
               '-blmin', '1e-8', '-prec', '12', '--mem', '64G', '--prefix', str(prefix)]
    if not fit_branches:
        command += ['-blfix']
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS=str(threads))
    (folder/'command.json').write_text(json.dumps(command, indent=2)+'\n')
    start = time.perf_counter()
    with (folder/'console.log').open('x') as log:
        proc = subprocess.Popen(['/usr/bin/time','-v','-o',str(folder/'time.txt')]+command,
                                stdout=log, stderr=subprocess.STDOUT, env=env,
                                start_new_session=True)
        try:
            code = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            import signal
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
            raise TimeoutError('Fixed-topology audit timed out: '+str(folder))
    seconds = time.perf_counter()-start
    if code:
        tail = (folder/'console.log').read_text()[-3000:]
        raise RuntimeError('IQ-TREE failed; inspect '+str(folder/'console.log')+'\n'+tail)
    report = Path(str(prefix)+'.iqtree').read_text()
    match = re.search(r'Log-likelihood of the tree: ([-+\d.eE]+)', report)
    if not match or not math.isfinite(float(match[1])):
        raise ValueError('Missing finite likelihood report')
    result_tree = Path(str(prefix)+'.treefile')
    old_labels, old_edges = tree_signature(topology)
    new_labels, new_edges = tree_signature(result_tree)
    if old_labels != new_labels or old_edges.keys() != new_edges.keys():
        raise AssertionError('Fixed tree topology/leaf set changed')
    length_change = max(abs(new_edges[k]-old_edges[k]) for k in old_edges)
    if not fit_branches and length_change > 2e-9:
        raise AssertionError('Fixed branches changed: '+str(length_change))
    result = dict(log_likelihood=float(match[1]), seconds=seconds, command=command,
                  tree=str(result_tree), leaves=len(old_labels), topology_unchanged=True,
                  maximum_branch_change=length_change, branches_fitted=fit_branches,
                  model=model, timing_scope='Offline fixed-topology scoring, NOT FASTA-to-tree')
    (folder/'result.json').write_text(json.dumps(result, indent=2)+'\n')
    return result
