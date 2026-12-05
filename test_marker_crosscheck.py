import unittest

from marker_crosscheck import balanced_marker_split, crosscheck, validate_ranges


LEAVES = [0,1,2,3,-1,-1]
WRONG = [(4,0,.05),(4,2,.05),(4,5,.01),(5,1,.05),(5,3,.05)]
PI = [.25]*4


class CrosscheckTest(unittest.TestCase):
    def data(self):
        a = 'A'*100+'C'*100
        b = 'G'*100+'T'*100
        # Enough proposal evidence to outweigh the contradictory checking
        # panel in a pooled sum, while the checking-panel veto still applies.
        return [a*20,a*20,b*20,b*20], [a,a,b,b], [a,b,a,b]

    def test_independent_marker_support_and_veto(self):
        propose, agree, disagree = self.data()
        ids = [0]*100+[1]*100
        positive = crosscheck(propose,agree,LEAVES,WRONG,PI,ids,2,2,4)
        negative = crosscheck(propose,disagree,LEAVES,WRONG,PI,ids,2,2,4)
        self.assertEqual(positive['arms']['marker_checked']['accepted_nni'],1)
        self.assertEqual(negative['arms']['marker_checked']['accepted_nni'],0)
        self.assertEqual(negative['arms']['pooled_score']['accepted_nni'],1)
        for a,b in zip(positive['candidates'],negative['candidates']):
            self.assertEqual(a['edge_id'],b['edge_id'])
            self.assertEqual(a['alternative'],b['alternative'])
            self.assertEqual(a['propose_gain'],b['propose_gain'])
        for result in (positive,negative):
            for arm in result['arms'].values():
                self.assertGreaterEqual(arm['final_propose_ll']+arm['final_check_ll'],
                                        arm['initial_propose_ll']+arm['initial_check_ll']-1e-6)
            arm=result['arms']['marker_checked']
            self.assertGreaterEqual(arm['final_propose_ll'],arm['initial_propose_ll']-1e-6)
            self.assertGreaterEqual(arm['final_check_ll'],arm['initial_check_ll']-1e-6)

    def test_checking_all_missing_has_no_support(self):
        propose, agree, _ = self.data()
        result=crosscheck(propose,['N'*200]*4,LEAVES,WRONG,PI,[0]*100+[1]*100,2,1,4)
        self.assertEqual(result['arms']['marker_checked']['accepted_nni'],0)
        for row in result['candidates']:
            self.assertAlmostEqual(row['check_gain'],0,places=5)
            self.assertEqual(row['check_positive_markers'],0)

    def test_threads_preserve_candidates_and_result(self):
        propose,agree,_=self.data()
        results=[crosscheck(propose,agree,LEAVES,WRONG,PI,[0]*100+[1]*100,2,t,4) for t in (1,4)]
        self.assertEqual(results[0]['candidates'],results[1]['candidates'])
        for name in results[0]['arms']:
            self.assertEqual(results[0]['arms'][name]['edges'],results[1]['arms'][name]['edges'])

    def test_invalid_marker_ids(self):
        propose,agree,_=self.data()
        for ids,count in [([0]*199,2),([0]*199+[2],2),([0]*200,1)]:
            with self.assertRaises(ValueError):
                crosscheck(propose,agree,LEAVES,WRONG,PI,ids,count,1,4)

    def test_split_is_complete_reproducible_and_no_marker_leakage(self):
        ranges=[dict(gene=f'g{i}',start=i*4,stop=(i+1)*4) for i in range(6)]
        seqs=['ACGT'*6,'ACGTNNNN'*3,'N'*4+'ACGT'*5]
        a=balanced_marker_split(seqs,ranges)
        b=balanced_marker_split(seqs,ranges)
        self.assertEqual(a,b)
        self.assertFalse(set(a['propose']) & set(a['check']))
        self.assertEqual(set(a['propose'])|set(a['check']),{r['gene'] for r in ranges})
        self.assertGreaterEqual(min(len(a['propose']),len(a['check'])),2)
        with self.assertRaises(ValueError):
            validate_ranges(ranges[:-1],24)


if __name__=='__main__':
    unittest.main()
