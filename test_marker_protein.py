import tempfile
import unittest
from pathlib import Path

import numpy as np

from marker_protein import translate, read_rows


class TranslationTest(unittest.TestCase):
    def test_codons_follow_the_phase_mask(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            # Columns: one unphased column, then ATG GCN TAA AAA with phase 1,2,3.
            mask = np.array([False] + [True, True, False] * 4)
            (folder/'m.fna').write_text('>a\nCATGGCTTAAAAA\n>b\n-atggcntgg-aa\n')
            np.save(folder/'mask.npy', mask)
            summary = translate(folder/'m.fna', folder/'mask.npy', folder/'p.faa')
            names, rows = read_rows(folder/'p.faa')
            self.assertEqual(names, ['a', 'b'])
            self.assertEqual(rows, ['MA-K', 'M-W-'])  # stop, ambiguity and gap become '-'
            self.assertEqual(summary['codons'], 4)

    def test_mismatched_mask_is_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            (folder/'m.fna').write_text('>a\nATG\n')
            np.save(folder/'mask.npy', np.array([True, True, False, True]))
            with self.assertRaises(ValueError):
                translate(folder/'m.fna', folder/'mask.npy', folder/'p.faa')


if __name__ == '__main__':
    unittest.main()
