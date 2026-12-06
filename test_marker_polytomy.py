"""Keep unresolved placement nodes; verify DNA likelihood and legal local moves."""
import math
from pathlib import Path
import random
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / '_build'))
from _marker_refine import refine, short_spr, nominate_nni, pooled_fixed, scope_fixed
from marker_spr import export_graph, load_graph, patch_edges
from marker_budget import run
from test_marker_spr import EDGES as BINARY_EDGES

PI = [.3, .2, .2, .3]


def independent_ll(rows, leaves, edges):
    """Double precision log-domain pruning, independent of native messages."""
    adj = [[] for _ in leaves]
    for u, v, t in edges:
        adj[u].append((v, t)); adj[v].append((u, t))
    def visit(u, parent):
        if leaves[u] >= 0:
            return np.array([[0. if c == b or c not in 'ACGT' else -np.inf
                              for b in 'ACGT'] for c in rows[leaves[u]]])
        total = np.zeros((len(rows[0]), 4))
        for v, t in adj[u]:
            if v == parent:
                continue
            child = visit(v, u)
            e = min(1-1e-8, max(1e-8, math.exp(-max(0., t)/(1-sum(p*p for p in PI)))))
            transition = (1-e)*np.array(PI)[None, :] + e*np.eye(4)
            for b in range(4):
                total[:, b] += np.logaddexp.reduce(child + np.log(transition[b]), axis=1)
        return total
    root = next(u for u, leaf in enumerate(leaves) if leaf < 0)
    return float(np.logaddexp.reduce(visit(root, -1) + np.log(PI), axis=1).sum())


def degrees(leaves, edges):
    result = [0]*len(leaves)
    for u, v, _ in edges:
        result[u] += 1; result[v] += 1
    return result


class PolytomyTest(unittest.TestCase):
    def test_large_star_is_finite_and_unresolved(self):
        n = 1000
        rows = ['ACGT'[i % 4] + 'N' for i in range(n)]
        leaves = list(range(n)) + [-1]
        edges = [(n, i, 0.) for i in range(n)]
        for threads in (1, 4):
            result = refine(rows, leaves, edges, PI, threads, 1, 64)
            self.assertTrue(math.isfinite(result['initial_log_likelihood']))
            self.assertAlmostEqual(result['initial_log_likelihood'], independent_ll(rows, leaves, edges), places=4)
            self.assertEqual(result['accepted_nni'], 0)
            self.assertEqual(degrees(leaves, result['edges']), degrees(leaves, edges))
        self.assertEqual(nominate_nni(rows, leaves, edges, PI, 1, 64)['edges'], [])

    def test_partial_binary_refinement_and_local_gain(self):
        rng = random.Random(1703)
        rows = [''.join(rng.choices('ACGTN', k=67)) for _ in range(10)]
        leaves = list(range(10)) + [-1]*6
        remap = lambda u: u+2 if u >= 8 else u
        edges = [(remap(u), remap(v), t) for u, v, t in BINARY_EDGES]
        edges += [(12, 8, .1), (12, 9, .2)]  # one degree-five node
        original_degrees = degrees(leaves, edges)
        results = [short_spr(rows, leaves, edges, PI, threads, 1000, 3, True) for threads in (1, 4)]
        self.assertEqual(results[0]['candidates'], results[1]['candidates'])
        self.assertEqual(results[0]['edges'], results[1]['edges'])
        result = results[0]
        self.assertEqual(result['nni_prescreened'], 6)
        self.assertAlmostEqual(result['initial_log_likelihood'], independent_ll(rows, leaves, edges), places=4)
        for candidate in result['candidates']:
            before = patch_edges(edges, candidate['before_patch'])
            after = patch_edges(edges, candidate['after_patch'])
            self.assertEqual(degrees(leaves, after), original_degrees)
            self.assertAlmostEqual(independent_ll(rows, leaves, after) - independent_ll(rows, leaves, before),
                                   candidate['local_gain'], delta=2e-4)
            export_graph([str(i) for i in range(10)], leaves, after)
        self.assertAlmostEqual(result['final_log_likelihood'], independent_ll(rows, leaves, result['edges']), places=4)
        # Fixed descriptors must not bypass the binary-path restriction.
        with self.assertRaisesRegex(ValueError, 'binary internal'):
            pooled_fixed(rows, rows, leaves, edges, PI, [[1, 0, 10, 8]], [i % 2 for i in range(67)], 2, 1)
        with self.assertRaisesRegex(ValueError, 'NNI descriptor'):
            pooled_fixed(rows, rows, leaves, edges, PI, [[0, 4, 1, 0]], [i % 2 for i in range(67)], 2, 1)
        # A joint fitting scope may span the polytomy without resolving it.
        scoped = scope_fixed(rows, rows, leaves, edges, PI, [[0, 2, 1, 0], [0, 10, 1, 0]], [[0, 1]], 0, 1)
        self.assertIsInstance(scoped, dict)

    def test_empty_wide_candidate_pool_preserves_star(self):
        labels = list('abcde')
        leaves = list(range(5)) + [-1]
        edges = [(5, i, .1) for i in range(5)]
        rows = ['ACGTACGT', 'ACGTACGT', 'AGGTAGGT', 'TGATTGAT', 'TGATTGAT']
        ranges = [dict(gene='a', start=0, stop=4), dict(gene='b', start=4, stop=6),
                  dict(gene='c', start=6, stop=8)]
        split = dict(propose=['a'], check=['b', 'c'])
        with tempfile.TemporaryDirectory() as folder:
            initial = Path(folder)/'initial.nwk'
            export_graph(labels, leaves, edges, initial)
            result = run(labels, rows, ranges, split, initial, Path(folder)/'output', 'wide', 1)
            self.assertEqual(result['accepted_candidate_ids'], [])
            self.assertEqual(result['fine_scored_alternatives'], 0)
            self.assertEqual(result['spr_slots'], 0)
            final_leaves, final_edges = load_graph(result['tree'], labels)
            self.assertEqual(sorted(degrees(final_leaves, final_edges)), [1]*5+[5])


if __name__ == '__main__':
    unittest.main()
