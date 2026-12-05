import random
import unittest

import numpy as np

from marker_crosscheck import crosscheck
from marker_spr import short_spr, patch_edges, export_graph
from test_marker_spr import LEAVES, EDGES, PI, LABELS, likelihood
from tree_regions import _Rooted
from _marker_refine import pooled_fixed


class PooledTest(unittest.TestCase):
    def data(self):
        rng=random.Random(17219)
        a=[''.join(rng.choices('ACGTN',k=127)) for _ in range(8)]
        b=[''.join(rng.choices('ACGTN',k=83)) for _ in range(8)]
        return a,b,[0]*40+[1]*43

    def test_exact_old_pooled_scores_selection_and_tree(self):
        a,b,ids=self.data()
        old=crosscheck(a,b,LEAVES,EDGES,PI,ids,2,2,64)
        specs=[[0,r['edge_id'],r['alternative'],0] for r in old['candidates']]
        now=pooled_fixed(a,b,LEAVES,EDGES,PI,specs,ids,2,2)
        for x,y in zip(old['candidates'],now['candidates']):
            self.assertEqual(x['propose_gain'],y['propose_gain'])
            self.assertEqual(x['check_gain'],y['check_gain'])
            self.assertEqual(x['check_marker_gains'],y['check_marker_gains'])
        self.assertEqual(now['accepted_candidate_ids'],old['arms']['pooled_score']['accepted_candidate_ids'])
        # Local graph orientation can differ without changing length or split.
        canonical=lambda es:sorted((min(u,v),max(u,v),t) for u,v,t in es)
        self.assertEqual(canonical(now['edges']),canonical(old['arms']['pooled_score']['edges']))

    def test_nni_protection_spr_dedup_and_full_likelihood(self):
        a,b,ids=self.data()
        old=crosscheck(a,b,LEAVES,EDGES,PI,ids,2,1,64)
        specs=[[0,r['edge_id'],r['alternative'],0] for r in old['candidates']]
        spr=short_spr([x+y for x,y in zip(a,b)],LEAVES,EDGES,PI,2,1000,3,True)
        extra=[[1,r['cut_edge'],r['attachment_node'],r['target_edge']] for r in spr['candidates'] if r['type']=='SPR']
        now=pooled_fixed(a,b,LEAVES,EDGES,PI,specs+extra+specs,ids,2,2)
        self.assertEqual(now['unique_candidates'],len(specs)+len(extra))
        self.assertEqual([r['source_id'] for r in now['candidates'][:len(specs)]],list(range(len(specs))))
        seen=set()
        for row in now['candidates']:
            before=patch_edges(EDGES,row['before_patch']);after=patch_edges(EDGES,row['after_patch'])
            self.assertAlmostEqual(likelihood(a,after)-likelihood(a,before),row['propose_gain'],delta=2e-4)
            self.assertAlmostEqual(likelihood(b,after)-likelihood(b,before),row['check_gain'],delta=2e-4)
            splits=frozenset(_Rooted(export_graph(LABELS,LEAVES,after),LABELS).splits)
            self.assertNotIn(splits,seen);seen.add(splits)
        self.assertGreaterEqual(now['final_propose_ll']+now['final_check_ll'],now['initial_propose_ll']+now['initial_check_ll']-1e-6)

    def test_invalid_and_inside_subtree_target(self):
        a,b,ids=self.data()
        for spec in ([2,0,0,0],[0,0,1,0],[1,2,9,0]):
            with self.assertRaises(ValueError):
                pooled_fixed(a,b,LEAVES,EDGES,PI,[spec],ids,2,1)


if __name__=='__main__':
    unittest.main()
