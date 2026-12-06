import unittest
import tempfile
from pathlib import Path

from marker_nni_audit import specifications, selection_trace, annotate
from test_marker_pooled import PooledTest
from test_marker_spr import LEAVES, EDGES, PI
from _marker_refine import nominate_nni, pooled_fixed


class ExhaustiveTest(unittest.TestCase):
    def test_omitting_candidate_files_does_not_change_inference(self):
        from marker_pooled import infer_fixed, split_sequences
        from marker_spr import load_graph, export_graph
        from test_marker_spr import LABELS
        a,b,_ = PooledTest().data()
        seqs = [x+y for x,y in zip(a,b)]
        ranges = [dict(gene='a',start=0,stop=127),dict(gene='b',start=127,stop=167),
                  dict(gene='c',start=167,stop=210)]
        split = dict(propose=['a'],check=['b','c'])
        _,_,_,_,pi = split_sequences(seqs,ranges,split)
        with tempfile.TemporaryDirectory() as tmp:
            initial=Path(tmp)/'initial.nwk'
            export_graph(LABELS,LEAVES,EDGES,initial)
            leaves,edges=load_graph(initial,LABELS)
            specs=specifications(dict(nni=nominate_nni(a,leaves,edges,pi,1,0),spr=[]),spr_slots=0)
            with_files=infer_fixed(LABELS,seqs,ranges,split,initial,specs,Path(tmp)/'with',1)
            without=infer_fixed(LABELS,seqs,ranges,split,initial,specs,Path(tmp)/'without',2,
                                export_candidates=False)
            self.assertEqual(Path(with_files['tree']).read_bytes(),Path(without['tree']).read_bytes())
            self.assertEqual(with_files['accepted_candidate_ids'],without['accepted_candidate_ids'])
            for old,new in zip(with_files['candidates'],without['candidates']):
                old.pop('tree')
                self.assertEqual(old,new)
            self.assertFalse((Path(tmp)/'without/candidates').exists())

    def test_both_alternatives_every_edge_and_identical_compact_scores(self):
        a, b, ids = PooledTest().data()
        nomination = dict(nni=nominate_nni(a, LEAVES, EDGES, PI, 2, 0), spr=[])
        specs = specifications(nomination, spr_slots=0)
        compact = specifications(nomination, compact_edges=2, spr_slots=0)
        self.assertEqual(len(specs), 2*(len(a)-3))
        self.assertEqual({tuple(s) for s in specs},
                         {(0, r['edge_id'], alt, 0) for r in nomination['nni']['edges'] for alt in (1, 2)})
        all_result = annotate(pooled_fixed(a,b,LEAVES,EDGES,PI,specs,ids,2,2), nomination)
        small = pooled_fixed(a,b,LEAVES,EDGES,PI,compact,ids,2,1)
        by_spec = {tuple(r['descriptor']): r for r in all_result['candidates']}
        for r in small['candidates']:
            other = by_spec[tuple(r['descriptor'])]
            for k in ('propose_gain','check_gain','before_patch','after_patch'):
                self.assertEqual(r[k], other[k])
            self.assertIn('first_loss_or_acceptance', other['decision'])

    def test_same_spr_quota_no_silent_backfill(self):
        rows = [dict(edge_id=i, preferred_alternative=1, edge_rank=i) for i in range(40)]
        spr = [dict(descriptor=[1,i,100,i+1]) for i in range(16)]
        nomination = dict(nni=dict(edges=rows), spr=spr)
        full = specifications(nomination)
        small = specifications(nomination, compact_edges=24)
        self.assertEqual(len(full), 96)
        self.assertEqual(len(small), 40)
        self.assertEqual(full[-16:], small[-16:])
        with self.assertRaises(ValueError):
            specifications(nomination, spr_slots=17)

    def test_conflict_thresholds_and_rollback_distinguished(self):
        rows = [dict(candidate_id=i, propose_gain=x, check_gain=y, pooled_gain=x+y,
                     conflicts=conflicts) for i,(x,y,conflicts) in enumerate([
                         (10,2,[1]), (9,2,[0]), (8,2,[]), (7,-7,[]), (1,10,[])])]
        result = dict(candidates=rows, ranked_candidate_ids=list(range(5)), accepted_candidate_ids=[0])
        trace = selection_trace(result)
        self.assertEqual([trace[i]['first_loss_or_acceptance'] for i in range(5)],
                         ['accepted','conflict','full_tree_rollback','pooled_gain_threshold','proposal_gain_threshold'])
        self.assertEqual(trace[1]['blockers'], [0])
        result['accepted_candidate_ids'] = [2]
        with self.assertRaises(ValueError):
            selection_trace(result)


if __name__ == '__main__':
    unittest.main()
