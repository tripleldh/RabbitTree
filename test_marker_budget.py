import unittest

from marker_spr import short_spr
from marker_crosscheck import crosscheck
from marker_budget import specifications
from pooled_fasta import CHECK_FAMILIES, PROPOSAL_FAMILIES, default_configuration
from test_marker_pooled import PooledTest
from test_marker_spr import LEAVES, EDGES, PI
from _marker_refine import nominate_nni, nominate_spr


class NominationTest(unittest.TestCase):
    def test_b_uses_current_phase_ranges_and_frozen_families(self):
        ordered = list(reversed(CHECK_FAMILIES + PROPOSAL_FAMILIES))
        summary = dict(positions=[1, 2], retain_unmapped=False,
                       markers=[dict(gene=gene, phase12=i+1) for i, gene in enumerate(ordered)],
                       selected_columns=sum(range(1, len(ordered)+1)))
        config = default_configuration(summary)
        widths = config['marker_ranges']
        self.assertEqual([r['gene'] for r in widths], ordered)
        self.assertEqual([r['stop']-r['start'] for r in widths], list(range(1, 32)))
        self.assertEqual([r['start'] for r in widths], [0]+[r['stop'] for r in widths[:-1]])
        self.assertEqual(config['split'], dict(propose=PROPOSAL_FAMILIES, check=CHECK_FAMILIES))
        with self.assertRaises(ValueError):
            default_configuration(dict(summary, markers=summary['markers'][1:]))
        with self.assertRaises(ValueError):
            default_configuration(dict(summary, selected_columns=summary['selected_columns']-1))

    def test_legacy_winners_and_both_alternatives(self):
        a, b, ids = PooledTest().data()
        old = crosscheck(a, b, LEAVES, EDGES, PI, ids, 2, 2, 64)
        now = nominate_nni(a, LEAVES, EDGES, PI, 2, 64)
        self.assertEqual(now['nni_alternatives_generated'], 2*(len(a)-3))
        self.assertTrue(all(len(r['prescreen_gains']) == 2 for r in now['edges']))
        for x, y in zip(old['candidates'], now['legacy_winners']):
            for key in ('edge_id', 'alternative', 'propose_gain'):
                self.assertEqual(x[key], y[key])
        empty = nominate_nni(a, LEAVES, EDGES, PI, 1, 0)
        self.assertEqual(empty['legacy_alternative_full_fits'], 0)
        self.assertEqual(empty['edges'], now['edges'])

    def test_spr_nomination_is_same_shortlist_without_full_fit(self):
        a, b, _ = PooledTest().data()
        sequences = [x+y for x, y in zip(a, b)]
        old = short_spr(sequences, LEAVES, EDGES, PI, 2, 24, 3, True)
        now = nominate_spr(sequences, LEAVES, EDGES, PI, 2, 24, 3)
        key = lambda r:(r['cut_edge'], r['attachment_node'], r['target_edge'])
        self.assertEqual({key(r):r['prescreen_gain'] for r in now['candidates']},
                         {key(r):r['prescreen_gain'] for r in old['candidates']})
        self.assertEqual(now['fully_scored_candidates'], 0)
        self.assertEqual(now['accepted_candidate_ids'], [])
        self.assertEqual(now['full_fit_seconds'], 0)

    def test_equal_budget_and_shared_spr_list(self):
        rows = [dict(edge_id=i, preferred_alternative=1+(i % 2)) for i in range(64)]
        spr = [dict(descriptor=[1, i, 0, i+1]) for i in range(32)]
        nomination = dict(nni=dict(edges=rows), spr=spr)
        a, b = [specifications(nomination, mode) for mode in ('single', 'paired')]
        self.assertEqual(len(a), 64); self.assertEqual(len(b), 64)
        self.assertEqual(a[-16:], b[-16:])
        self.assertEqual(len({s[1] for s in a[:48]}), 48)
        self.assertEqual(len({s[1] for s in b[:48]}), 24)
        self.assertTrue(all([0, i, j, 0] in b for i in range(24) for j in (1, 2)))
        with self.assertRaises(ValueError):
            specifications(nomination, 'paired', 64, 15)


if __name__ == '__main__':
    unittest.main()
