from pathlib import Path
import tempfile
import unittest

from marker_pooled import split_sequences
from marker_spr import export_graph, patch_edges
from marker_nni_audit import specifications
from marker_local_refit import infer_local_refit, local_groups
from test_marker_pooled import PooledTest
from test_marker_spr import LEAVES, EDGES, LABELS
from tree_regions import _Rooted
from _marker_refine import nominate_nni, pooled_fixed, refine


class LocalRefitTest(unittest.TestCase):
    def test_all_three_nni_shapes_share_scope_and_scores_are_whole_tree_gains(self):
        a,b,ids = PooledTest().data()
        seqs = [x+y for x,y in zip(a,b)]
        ranges = [dict(gene='a', start=0, stop=127), dict(gene='b', start=127, stop=167),
                  dict(gene='c', start=167, stop=210)]
        split = dict(propose=['a'], check=['b','c'])
        _, _, _, _, pi = split_sequences(seqs, ranges, split)
        nomination = dict(nni=nominate_nni(a, LEAVES, EDGES, pi, 1, 0),spr=[])
        specs = specifications(nomination,spr_slots=0)
        # Export/import preserves topology but renumbers nodes. Use the same
        # loader as inference so frozen descriptors refer to identical nodes.
        from marker_spr import load_graph
        with tempfile.TemporaryDirectory() as tmp:
            initial = Path(tmp)/'initial.nwk'
            export_graph(LABELS, LEAVES, EDGES, initial)
            leaves, edges = load_graph(initial, LABELS)
            nomination['nni'] = nominate_nni(a, leaves, edges, pi, 1, 0)
            specs = specifications(nomination,spr_slots=0)
            frozen = pooled_fixed(a,b,leaves,edges,pi,specs,ids,2,1)
            frozen['frequencies'] = pi
            self.assertTrue(all(len(g)==2 for g in local_groups(frozen['candidates'])))
            result = infer_local_refit(LABELS, seqs, ranges, split, initial, frozen,
                                       Path(tmp)/'result', threads=2, sweeps=20)
            self.assertEqual(len(result['candidates']),len(specs))
            for row, old in zip(result['candidates'],frozen['candidates']):
                before = patch_edges(edges,row['before_patch'])
                after = patch_edges(edges,row['after_patch'])
                for seq, key in ((a,'propose_gain'),(b,'check_gain')):
                    ll0 = refine(seq,leaves,before,pi,1,0,1)['initial_log_likelihood']
                    ll1 = refine(seq,leaves,after,pi,1,0,1)['initial_log_likelihood']
                    self.assertAlmostEqual(ll1-ll0,row[key],delta=2e-4)
                new_tree = export_graph(LABELS,leaves,after)
                old_tree = export_graph(LABELS,leaves,patch_edges(edges,old['after_patch']))
                self.assertEqual(_Rooted(new_tree,LABELS).splits,_Rooted(old_tree,LABELS).splits)
            self.assertGreaterEqual(result['final_propose_ll']+result['final_check_ll'],
                                    result['initial_propose_ll']+result['initial_check_ll']-1e-6)


if __name__ == '__main__':
    unittest.main()
