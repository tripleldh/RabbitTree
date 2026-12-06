"""Optional integration tests: RABBITTREE_IQTREE points to an installed binary."""
import os
from pathlib import Path
import random
import tempfile
import unittest

import numpy as np

from fixed_topology_likelihood import model_string, run_fixed, write_alignment
from marker_spr import export_graph
from test_marker_spr import LEAVES, EDGES, LABELS, PI, likelihood


class ModelTest(unittest.TestCase):
    def test_fixed_model_parameters(self):
        self.assertTrue(model_string('F81', PI).startswith('F81+F{'))
        self.assertIn('GTR{1,2,3,4,5}', model_string('GTR_G4',PI,[2,4,6,8,10,2],.7))
        for pi in ([.2]*4, [0,.3,.3,.4], [float('nan'),.2,.2,.6]):
            with self.assertRaises(ValueError):
                model_string('F81',pi)

    @unittest.skipUnless(os.environ.get('RABBITTREE_IQTREE'), 'Installed IQ-TREE not specified')
    def test_fixed_likelihood_masking_and_whole_branch_fit(self):
        binary = os.environ['RABBITTREE_IQTREE']
        rng = random.Random(7103)
        sequences = [''.join(rng.choices('ACGTN-', k=150)) for _ in LABELS]
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            tree = base/'tree.nwk'
            export_graph(LABELS,LEAVES,EDGES,tree)
            for key,rows in [('full', sequences),
                             ('masked',[s if i < 4 else 'N'*len(s) for i,s in enumerate(sequences)])]:
                aln = base/(key+'.fna')
                write_alignment(aln,LABELS,rows)
                result = run_fixed(binary,aln,tree,model_string('F81',PI),base/key,
                                   fit_branches=False, threads=2,timeout=30)
                self.assertAlmostEqual(result['log_likelihood'],likelihood(rows,EDGES),delta=1e-5)
                self.assertEqual(result['leaves'],8)
            fitted = run_fixed(binary,base/'full.fna',tree,model_string('F81',PI),base/'fit',
                               fit_branches=True,threads=2,timeout=30)
            self.assertGreater(fitted['log_likelihood'],likelihood(sequences,EDGES))
            rescored = run_fixed(binary,base/'full.fna',fitted['tree'],model_string('F81',PI),base/'rescore',
                                 fit_branches=False,threads=2,timeout=30)
            self.assertAlmostEqual(fitted['log_likelihood'],rescored['log_likelihood'],delta=1e-5)
            gtr = run_fixed(binary,base/'full.fna',tree,
                            model_string('GTR_G4',PI,[1,2,3,4,5,1],.7),base/'gtr',
                            fit_branches=False,threads=2,timeout=30)
            self.assertEqual(gtr['leaves'],8)
            # Independent double-precision pruning with an explicitly formed
            # GTR transition matrix and mean-discretized gamma categories.
            from scipy.linalg import expm
            from scipy.special import gammainc
            from scipy.stats import gamma
            pi = np.asarray(PI)
            q = np.zeros((4,4))
            for rate,(i,j) in zip([1,2,3,4,5,1],[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]):
                q[i,j], q[j,i] = rate*pi[j], rate*pi[i]
            np.fill_diagonal(q,-q.sum(axis=1))
            q /= -(pi*np.diag(q)).sum()
            bounds = gamma.ppf(np.arange(5)/4,.7,scale=1/.7)
            rates = np.diff(gammainc(1.7,bounds*.7))*4
            adj = [[] for _ in LEAVES]
            for u,v,t in EDGES:
                adj[u].append((v,t));adj[v].append((u,t))
            def category_likelihood(rate,rows):
                def visit(u,parent):
                    if LEAVES[u]>=0:
                        return np.asarray([[c==b or c not in 'ACGT' for b in 'ACGT']
                                           for c in rows[LEAVES[u]]],dtype=float)
                    value = np.ones((len(rows[0]),4))
                    for v,t in adj[u]:
                        if v!=parent:
                            value *= visit(v,u)@expm(q*t*rate).T
                    return value
                return visit(8,-1)@pi
            expected = np.log(sum(category_likelihood(rate,sequences) for rate in rates)/4).sum()
            self.assertAlmostEqual(gtr['log_likelihood'],expected,delta=1e-5)
            masked = [s if i<4 else 'N'*len(s) for i,s in enumerate(sequences)]
            gtr_mask = run_fixed(binary,base/'masked.fna',tree,
                                 model_string('GTR_G4',PI,[1,2,3,4,5,1],.7),base/'gtr_mask',
                                 fit_branches=False,threads=2,timeout=30)
            expected_mask = np.log(sum(category_likelihood(rate,masked) for rate in rates)/4).sum()
            self.assertAlmostEqual(gtr_mask['log_likelihood'],expected_mask,delta=1e-5)


if __name__ == '__main__':
    unittest.main()
