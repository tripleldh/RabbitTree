import random
import unittest

from marker_spr import patch_edges, export_graph
from _marker_refine import short_spr, scope_fixed
from test_marker_spr import LEAVES, EDGES, PI, LABELS, likelihood
from tree_regions import _Rooted


class ScopeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng=random.Random(18227)
        cls.a=[''.join(rng.choices('ACGTN-',k=67)) for _ in range(8)]
        cls.b=[''.join(rng.choices('ACGTN-',k=43)) for _ in range(8)]
        pool=short_spr(cls.a,LEAVES,EDGES,PI,2,1000,3,True)
        cls.specs=[[1,r['cut_edge'],r['attachment_node'],r['target_edge']]
                   for r in pool['candidates'] if r['type']=='SPR'][:12]
        cls.groups=[list(range(len(cls.specs)))]

    def test_same_scope_and_independent_full_tree_likelihood(self):
        for sweeps in (0,2):
            result=scope_fixed(self.a,self.b,LEAVES,EDGES,PI,self.specs,self.groups,sweeps,2)
            group=result['groups'][0];base=patch_edges(EDGES,group['before_patch'])
            allowed={r[0] for r in group['before_patch']}
            for row in result['candidates']:
                after=patch_edges(EDGES,row['after_patch'])
                self.assertEqual({r[0] for r in row['after_patch']},allowed)
                self.assertAlmostEqual(likelihood(self.a,after)-likelihood(self.a,base),row['propose_gain'],delta=2e-4)
                self.assertAlmostEqual(likelihood(self.b,after)-likelihood(self.b,base),row['check_gain'],delta=2e-4)
                self.assertEqual(len(_Rooted(export_graph(LABELS,LEAVES,after),LABELS).splits),5)

    def test_threads_and_no_fit_topology_invariance(self):
        a=scope_fixed(self.a,self.b,LEAVES,EDGES,PI,self.specs,self.groups,2,1)
        b=scope_fixed(self.a,self.b,LEAVES,EDGES,PI,self.specs,self.groups,2,4)
        self.assertEqual(a['candidates'],b['candidates']);self.assertEqual(a['groups'],b['groups'])
        zero=scope_fixed(self.a,self.b,LEAVES,EDGES,PI,self.specs,self.groups,0,1)
        for x,y in zip(a['candidates'],zero['candidates']):
            tx=export_graph(LABELS,LEAVES,patch_edges(EDGES,x['after_patch']))
            ty=export_graph(LABELS,LEAVES,patch_edges(EDGES,y['after_patch']))
            self.assertEqual(_Rooted(tx,LABELS).splits,_Rooted(ty,LABELS).splits)

    def test_partition_validation(self):
        for groups in ([],[[]],[list(range(len(self.specs)-1))],[list(range(len(self.specs))),[0]]):
            with self.assertRaises(ValueError):
                scope_fixed(self.a,self.b,LEAVES,EDGES,PI,self.specs,groups,2,1)


if __name__=='__main__':unittest.main()
