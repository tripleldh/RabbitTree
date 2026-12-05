import unittest

import numpy as np

from marker_scale import fit_scales, scaled_distance, weighted_overlap


class TestMarkerScale(unittest.TestCase):
    def test_recovers_known_scales_and_masked_distances(self):
        widths = np.array([100, 200])
        n = np.array([[100, 100], [200, 200]])
        m = np.array([[2, 4], [10, 20]])
        rates, info = fit_scales(m, n, widths)
        np.testing.assert_allclose(rates, [.5, 1.25], rtol=0, atol=1e-14)
        self.assertAlmostEqual(info['normalized_length_weighted_mean'], 1)
        np.testing.assert_allclose(scaled_distance(m, n, rates), [.04, .08])
        n[1] = 0
        m[1] = 0
        np.testing.assert_allclose(scaled_distance(m, n, rates), [.04, .08])

    def test_common_composition_changes_only_one_global_factor(self):
        n = np.array([[100, 200, 300], [400, 800, 1200]])
        m = np.array([[2, 12, 23], [42, 99, 254]])
        rates = np.array([.7, 1.3])
        raw = m.sum(axis=0)/n.sum(axis=0)
        corrected = scaled_distance(m, n, rates)
        np.testing.assert_allclose(corrected/raw, np.repeat(500/590, 3), atol=1e-14)

    def test_no_observation_stays_missing(self):
        n = np.array([[0, 100], [0, 200]])
        m = np.array([[0, 2], [0, 10]])
        result = scaled_distance(m, n, [1, 1])
        self.assertTrue(np.isnan(result[0]))
        self.assertEqual(result[1], .04)

    def test_no_hidden_clipping(self):
        self.assertEqual(scaled_distance([[8]], [[10]], [.5])[0], 1.6)

    def test_fit_is_invariant_to_pair_order(self):
        n = np.array([[100, 100, 90], [200, 180, 200]])
        m = np.array([[2, 4, 6], [10, 20, 30]])
        a, _ = fit_scales(m, n, [100, 200])
        b, _ = fit_scales(m[:, ::-1], n[:, ::-1], [100, 200])
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-14)

    def test_invalid_or_unidentifiable_inputs(self):
        for m, n, width in [([[0]], [[0]], [1]), ([[0]], [[10]], [10]),
                            ([[11]], [[10]], [10]), ([[2]], [[10]], [0]),
                            ([[np.nan]], [[10]], [10])]:
            with self.assertRaises(ValueError):
                fit_scales(m, n, width)
        with self.assertRaises(ValueError):
            scaled_distance([[1]], [[10]], [0])

    def test_weighted_overlap_matches_literal_counts(self):
        sequences = ['ACG-N.CATT', 'AGTAN-ACTT', 'AGGAN-ACGT', 'NNNNNNNNNN', '----------']
        genes = [('a', 0, 4), ('b', 4, 10)]
        rates = [.7, 1.3]
        weighted, observed, meta = weighted_overlap(sequences, genes, rates)
        for i, left in enumerate(sequences):
            for j, right in enumerate(sequences):
                counts = [sum(x in 'ACGT' and y in 'ACGT' for x,y in zip(left[a:b],right[a:b])) for _,a,b in genes]
                self.assertEqual(observed[i,j], sum(counts))
                self.assertAlmostEqual(weighted[i,j], sum(n*r for n,r in zip(counts,rates)))
        self.assertLess(meta[1]['unique_validity_masks'], len(sequences))

    def test_partition_overlap_gap_and_duplicates_rejected(self):
        for parts in [[('a',0,2),('b',1,4)], [('a',0,1),('b',2,4)],
                      [('a',0,2),('a',2,4)], [('a',0,3)], []]:
            with self.assertRaises(ValueError):
                weighted_overlap(['ACGT'], parts, [1]*len(parts))


if __name__ == '__main__':
    unittest.main()
