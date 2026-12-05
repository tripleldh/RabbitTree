import unittest
from collections import Counter

import numpy as np

from marker_stability import (residue_coordinates, compare_pairs, codon_units,
                              codon_closure, runs, matched_blocks)


class StabilityTests(unittest.TestCase):
    def test_column_translation_preserves_original_pairs(self):
        a, b = [0,1,3,4], [6,7,9,10]
        new_a, new_b = [-1,-1,0,1,-1,3,4], [-1,-1,6,7,-1,9,10]
        state, partner = compare_pairs(a,b,new_a,new_b)
        self.assertEqual(state.tolist(), [0]*4)
        self.assertEqual(partner.tolist(), b)

    def test_in_frame_partner_change_is_not_missing(self):
        state, partner = compare_pairs([0,1,3,4],[6,7,9,10],[0,1,3,-1],[9,10,-1,13])
        self.assertEqual(state.tolist(), [1,1,2,2])
        self.assertEqual(partner.tolist(), [9,10,-1,-1])

    def test_coordinate_rows_reconstruct_oriented_original(self):
        self.assertEqual(residue_coordinates('A-TG..C','ATGC').tolist(),[0,-1,1,2,-1,-1,3])
        with self.assertRaises(ValueError): residue_coordinates('ATGC','AGTC')
        with self.assertRaises(ValueError): compare_pairs([0],[2],[0,0],[2,3])

    def test_codon_closure_removes_both_positions_not_adjacent_modulo(self):
        ids, boundaries, units = codon_units([[0,1,3,4,6],[-1,4,6,7,9]])
        self.assertEqual(codon_closure([1,0,0,0,0],ids).tolist(),[True,True,False,False,False])
        self.assertFalse(boundaries[1]); self.assertFalse(boundaries[3])
        self.assertEqual(sorted(map(len,units)),[1,2,2])
        with self.assertRaises(ValueError): codon_units([[0,1,2]])

    def test_matched_control_exact_counts_runs_bins_and_reproducible(self):
        phase12=np.array([3*(j//2)+j%2 for j in range(80)])
        ids, boundaries, _ = codon_units([phase12])
        target=np.zeros(80,dtype=bool);target[4:8]=True;target[20:26]=True;target[40:44]=True
        counts=np.full(80,90)
        mask, meta=matched_blocks(target,counts,100,boundaries,173)
        other,_=matched_blocks(target,counts,100,boundaries,173)
        np.testing.assert_array_equal(mask,other)
        np.testing.assert_array_equal(mask,codon_closure(mask,ids))
        self.assertEqual(int(mask.sum()),14)
        self.assertEqual(Counter(b-a for a,b in runs(mask)),Counter([4,6,4]))
        self.assertTrue(meta['changed'])
        self.assertEqual(meta['target_missing_rate'],meta['control_missing_rate'])

    def test_missingness_and_run_matching_do_not_use_nucleotide_states(self):
        ids,boundaries,_=codon_units([[3*(j//2)+j%2 for j in range(120)]])
        counts=np.repeat([100,95,85],40)
        target=np.zeros(120,dtype=bool)
        for a in (4,48,90):target[a:a+4]=True
        mask,meta=matched_blocks(target,counts,100,boundaries,981)
        self.assertEqual(Counter(counts[target]),Counter(counts[mask]))
        np.testing.assert_array_equal(mask,codon_closure(mask,ids))

    def test_phase_patterns_allow_nonadjacent_reference_codon_links(self):
        phase=np.tile([1,2],60)
        target=np.zeros(120,dtype=bool);target[8:12]=True;target[21:26]=True
        mask,meta=matched_blocks(target,np.full(120,90),100,np.ones(121,dtype=bool),43,phases=phase)
        for r in meta['assignments']:
            np.testing.assert_array_equal(phase[r['target_start']:r['target_stop']],
                                          phase[r['random_start']:r['random_stop']])
        self.assertEqual(Counter(b-a for a,b in runs(mask)),Counter([4,5]))


if __name__ == '__main__': unittest.main()
