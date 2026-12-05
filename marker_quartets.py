"""Select a compatible mixture of B and fast-search splits using the 31 DNA marker trees."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

import dendropy
import numpy as np

from marker_pipeline import complete_missing, pairwise_counts
from _marker_refine import marker_quartet_scores
from split_pool import SplitPool
from tree_regions import _Rooted


def read_tree(path):
    return dendropy.Tree.get(path=str(path), schema='newick', rooting='force-unrooted',
                             preserve_underscores=True)


def marker_groups(sequences, start, stop):
    missing = str.maketrans({base: '-' for base in 'RYSWKMBDHVN?.'})
    groups = {}
    for index, full in enumerate(sequences):
        seq = full[start:stop].upper().translate(missing)
        if 2*seq.count('-') < stop-start:
            groups.setdefault(seq, []).append(index)
    return groups


def informative_sites(patterns):
    if len(patterns) < 4:
        return 0
    bases = np.frombuffer(''.join(patterns).encode('ascii'), dtype=np.uint8).reshape(len(patterns), -1)
    repeated = np.array([np.count_nonzero(bases == ord(b), axis=0) >= 2 for b in 'ACGT'])
    return int(np.count_nonzero(repeated.sum(axis=0) >= 2))


def encode_gene(tree, groups, samples, informative):
    leaves, offsets, children, lengths = [], [0], [], []
    weights = np.zeros(samples)

    def add(leaf, descendants, length):
        index = len(leaves)
        leaves.append(leaf)
        children.extend(descendants)
        offsets.append(len(children))
        lengths.append(length)
        return index

    nodes = {}
    for node in tree.postorder_node_iter():
        length = float(node.edge_length or 0)
        if not np.isfinite(length):
            raise ValueError('Non-finite marker branch length')
        # IQ-TREE uses a numerical floor for branches with no measured length.
        length = length if length > 1.01e-6 else 0.
        if node.is_leaf():
            copies = groups[node.taxon.label]
            weights[copies] = 1/len(copies)
            if len(copies) == 1:
                nodes[node] = add(copies[0], [], length)
            else:
                tips = [add(i, [], 0.) for i in copies]
                nodes[node] = add(-1, tips, length)
        else:
            nodes[node] = add(-1, [nodes.pop(c) for c in node.child_node_iter()], length)
    return leaves, offsets, children, weights, np.exp(-informative*np.asarray(lengths))


def infer_gene(marker, sequences, iqtree, dnj, work, workers, fast_search):
    groups = marker_groups(sequences, marker['start'], marker['stop'])
    patterns = list(groups)
    information = informative_sites(patterns)
    if not information:
        return information, None
    # At strictly more than half coverage per sequence every pair has observed overlap.
    mismatches, observed = pairwise_counts(patterns, workers)
    distances = mismatches / observed
    keys = [f'R{i}' for i in range(len(patterns))]
    folder = work/marker['gene']
    folder.mkdir()
    alignment = folder/'marker.fna'
    with alignment.open('x') as stream:
        for name, pattern in zip(keys, patterns):
            stream.write(f'>{name}\n{pattern}\n')
    matrix = folder/'marker.phy'
    row_format = '\t%.17g'*len(keys) + '\n'
    with matrix.open('x') as stream:
        stream.write(f'{len(keys)}\n')
        for name, row in zip(keys, distances):
            stream.write(name + row_format % tuple(row))
    initial = folder/'dnj.nwk'
    with (folder/'dnj.log').open('x') as log:
        status = subprocess.run([str(dnj), 'tree', '-m', 'dnj', '-t', str(workers), '-i', str(matrix),
                                 '-o', str(initial)], stdout=log, stderr=subprocess.STDOUT)
    if status.returncode:
        raise RuntimeError(f"{marker['gene']} DNJ failed: {(folder/'dnj.log').read_text()[-1600:]}")
    matrix.unlink()
    try:
        path, _ = fast_search(iqtree, alignment, initial, keys, folder/'ml', workers)
    except RuntimeError as exc:
        raise RuntimeError(f"{marker['gene']} IQ-TREE failed: {(folder/'ml/stdout.log').read_text()[-1600:]}") from exc
    return information, encode_gene(read_tree(path), dict(zip(keys, groups.values())), len(sequences), information)


def select_topology(first, fast, labels, evidence, threads):
    pool = SplitPool([first, fast], labels)
    keys = sorted({tuple(sorted((a, b, pool.full ^ parent)))
                   for parent, choices in pool.children.items() for a, b in choices})
    n = len(labels)
    colors = np.zeros((len(keys), n), dtype=np.uint8)
    for i, parts in enumerate(keys):
        for side, mask in enumerate(parts[1:], 1):
            bits = np.frombuffer(mask.to_bytes((n+7)//8, 'little'), dtype=np.uint8)
            colors[i, np.unpackbits(bits, bitorder='little')[:n] != 0] = side
    workers = min(threads, 8)

    def score(item):
        information, encoded = item
        if not information:
            return np.zeros(len(keys))
        return marker_quartet_scores(*encoded, colors, max(1, threads//workers))

    with ThreadPoolExecutor(max_workers=workers) as executor:
        per_gene = np.stack(list(executor.map(score, evidence)))
    info = np.sqrt([x[0] for x in evidence])
    values = dict(zip(keys, info @ per_gene))
    newick, _ = pool.optimize(lambda a, b, c: values[tuple(sorted((a, b, c)))])
    mixed = dendropy.Tree.get(data=newick, schema='newick', rooting='force-unrooted', preserve_underscores=True)
    selected = _Rooted(mixed, labels).splits
    fast_splits = _Rooted(fast, labels).splits
    if len(selected) != n-3 or not (pool.first & fast_splits <= selected <= pool.splits):
        raise ValueError('Selected topology violates the B/fast split constraint')
    return mixed, dict(candidate_splits=len(pool.splits), B_only_selected=len(selected-fast_splits),
                       fast_only_selected=len(selected-pool.first))


def fit_lengths(tree, labels, distances):
    """Estimate each branch from distances between its incident clades, in p-distance units."""
    if distances.shape != (len(labels), len(labels)) or not np.isfinite(distances).all():
        raise ValueError('A finite distance matrix is required for every tree tip')
    index = {name: i for i, name in enumerate(labels)}
    full = (1 << len(labels)) - 1
    masks = {}
    for node in tree.postorder_node_iter():
        masks[node] = (1 << index[node.taxon.label] if node.is_leaf()
                       else sum(masks[c] for c in node.child_node_iter()))

    def sides(node, excluded):
        masks_here = [masks[c] for c in node.child_node_iter() if c is not excluded]
        if node.parent_node is not None and node.parent_node is not excluded:
            masks_here.append(full ^ masks[node])
        return masks_here

    @lru_cache(maxsize=None)
    def indices(mask):
        packed = np.frombuffer(mask.to_bytes((len(labels)+7)//8,'little'),np.uint8)
        return np.flatnonzero(np.unpackbits(packed,bitorder='little')[:len(labels)])

    @lru_cache(maxsize=None)
    def mean(a, b):
        return float(distances[np.ix_(indices(a), indices(b))].mean())

    def avg(a, b):
        return mean(min(a,b),max(a,b))

    clipped = 0
    for node in tree.preorder_node_iter():
        parent = node.parent_node
        if parent is None:
            continue
        u, v = sides(parent, node)
        if node.is_leaf():
            tip = masks[node]
            length = (avg(tip,u) + avg(tip,v) - avg(u,v))/2
        else:
            a, b = sides(node, parent)
            length = (avg(a,u)+avg(a,v)+avg(b,u)+avg(b,v))/4 - (avg(a,b)+avg(u,v))/2
        clipped += length < 0
        node.edge_length = max(0., length)
    return clipped


def refine(iqtree, dnj, alignment, starting, labels, sequences, markers, output, threads, fast_search):
    """Run the full-panel search and the independent locus searches within one thread budget."""
    started = perf_counter()
    full_workers = min(32, max(1, threads//2))
    gene_budget = max(1, threads-full_workers)
    gene_jobs = min(16, len(markers), gene_budget)
    gene_threads = max(1, gene_budget//gene_jobs)
    with TemporaryDirectory(dir=output, prefix='marker-search-') as temp:
        def infer(marker):
            return infer_gene(marker, sequences, iqtree, dnj, Path(temp), gene_threads, fast_search)

        with ThreadPoolExecutor(max_workers=1) as full, ThreadPoolExecutor(max_workers=gene_jobs) as genes:
            future = full.submit(fast_search, iqtree, alignment, starting, labels, output/'iqtree_fast', full_workers)
            if threads == 1:
                future.result()
            evidence = list(genes.map(infer, markers))
            fast_path, fast_metrics = future.result()
    first, fast = read_tree(starting), read_tree(fast_path)
    stats = dict(informative_sites={m['gene']: i for m, (i, _) in zip(markers,evidence)},
                 marker_jobs=gene_jobs, threads_per_marker=gene_threads)
    if (len(labels) < 4 or any(len(_Rooted(t, labels).splits) != len(labels)-3 for t in (first,fast))):
        stats['fallback'] = 'Input trees have no fully resolved binary candidate pool'
        final = fast_path
    else:
        mixed, split_counts = select_topology(first, fast, labels, evidence, threads)
        raw = np.load(output/'pipeline/raw_observed.npy', allow_pickle=False)
        distances, _ = complete_missing(raw)
        stats.update(split_counts)
        stats['negative_lengths_clipped'] = fit_lengths(mixed, labels, distances)
        final = output/'refinement/marker_quartets.nwk'
        mixed.write(path=str(final), schema='newick', unquoted_underscores=True, suppress_rooting=True)
    stats['seconds_including_full_search'] = perf_counter()-started
    return final, fast_metrics, stats
