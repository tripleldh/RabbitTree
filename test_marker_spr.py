"""Small-tree independent likelihood and exact-topology SPR audits."""
import math
from pathlib import Path
import random
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent/'_build'))
from _marker_refine import short_spr
from marker_spr import export_graph, patch_edges
from tree_regions import _Rooted

LEAVES = list(range(8)) + [-1]*6
EDGES = [(8,0,.12),(8,1,.13),(8,9,.14),(9,2,.15),(9,10,.16),
         (10,3,.17),(10,11,.18),(11,4,.19),(11,12,.20),(12,5,.21),
         (12,13,.22),(13,6,.23),(13,7,.24)]
PI = [.3,.2,.2,.3]
LABELS = list('abcdefgh')


def likelihood(sequences, edges):
    """Independent double-precision numpy pruning, no native local messages."""
    adj = [[] for _ in LEAVES]
    for u,v,t in edges:
        adj[u].append((v,t));adj[v].append((u,t))
    beta = 1/(1-sum(x*x for x in PI))
    def visit(u, parent):
        if LEAVES[u] >= 0:
            return np.array([[float(c == b or c not in 'ACGT') for b in 'ACGT']
                             for c in sequences[LEAVES[u]]])
        value = np.ones((len(sequences[0]), 4))
        for v,t in adj[u]:
            if v == parent:
                continue
            child = visit(v,u)
            factor = min(1-1e-8, max(1e-8, math.exp(-beta*max(0,t))))
            value *= factor*child + (1-factor)*(child@PI)[:,None]
        return value
    return float(np.log(visit(8,-1)@PI).sum())


class SPRTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = random.Random(30211)
        cls.rows = [''.join(rng.choices('ACGTN-',k=101)) for _ in range(8)]
        cls.result = short_spr(cls.rows,LEAVES,EDGES,PI,4,1000,3,True)

    def test_exact_local_gain_against_independent_whole_tree(self):
        self.assertAlmostEqual(self.result['initial_log_likelihood'], likelihood(self.rows,EDGES), places=4)
        # Every generated topology on this small tree is fully scored.
        for row in self.result['candidates']:
            before = likelihood(self.rows,patch_edges(EDGES,row['before_patch']))
            after = likelihood(self.rows,patch_edges(EDGES,row['after_patch']))
            self.assertAlmostEqual(after-before,row['local_gain'],delta=2e-4)

    def test_binary_legal_unique_full_leaf_candidates(self):
        original = _Rooted(export_graph(LABELS,LEAVES,EDGES),LABELS).splits
        seen = set()
        for row in self.result['candidates']:
            graph = patch_edges(EDGES,row['after_patch'])
            splits = frozenset(_Rooted(export_graph(LABELS,LEAVES,graph),LABELS).splits)
            self.assertEqual(len(splits),5)
            self.assertNotIn(splits,seen)
            seen.add(splits)
            self.assertEqual(len(splits-original),row['changed_splits'])
            self.assertNotEqual(splits,original)
            if row['type'] == 'NNI':
                self.assertEqual(row['changed_splits'],1)
            else:
                self.assertGreaterEqual(row['changed_splits'],2)
                self.assertIn(row['hops'],[2,3])
        self.assertEqual(self.result['nni_prescreened'],10)
        self.assertGreater(self.result['spr_prescreened'],10)

    def test_budget_threads_and_global_monotonicity(self):
        a = short_spr(self.rows,LEAVES,EDGES,PI,1,7,3,True)
        b = short_spr(self.rows,LEAVES,EDGES,PI,4,7,3,True)
        self.assertEqual(a['candidates'],b['candidates'])
        self.assertEqual(a['accepted_candidate_ids'],b['accepted_candidate_ids'])
        self.assertEqual(a['edges'],b['edges'])
        self.assertEqual(a['fully_scored_candidates'],7)
        self.assertGreaterEqual(a['final_log_likelihood'],a['initial_log_likelihood'])
        self.assertAlmostEqual(likelihood(self.rows,a['edges']),a['final_log_likelihood'],places=4)

    def test_nni_control_never_generates_spr(self):
        result = short_spr(self.rows,LEAVES,EDGES,PI,2,64,3,False)
        self.assertEqual(result['spr_prescreened'],0)
        self.assertEqual(len(result['candidates']),10)
        self.assertTrue(all(row['type'] == 'NNI' for row in result['candidates']))

    def test_missing_columns_are_neutral(self):
        a = short_spr(self.rows,LEAVES,EDGES,PI,2,6,2,True)
        b = short_spr([s+'NNNN' for s in self.rows],LEAVES,EDGES,PI,2,6,2,True)
        self.assertEqual([r['after_patch'] for r in a['candidates']], [r['after_patch'] for r in b['candidates']])
        self.assertAlmostEqual(a['final_log_likelihood'],b['final_log_likelihood'],places=5)

    def test_invalid_configuration(self):
        for radius in (1,5):
            with self.assertRaises(ValueError):
                short_spr(self.rows,LEAVES,EDGES,PI,1,4,radius,True)
        with self.assertRaises(ValueError):
            short_spr(self.rows,LEAVES,EDGES,PI,1,0,3,True)


if __name__ == '__main__':
    unittest.main()
