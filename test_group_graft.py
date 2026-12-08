import tempfile
import unittest
from pathlib import Path

from group_graft import graft_groups, read_group_trees


class GraftTest(unittest.TestCase):
    def test_leaf_is_replaced_by_its_group_and_keeps_its_branch(self):
        groups = {'B': (3, '((B:1,b1:1):2,b2:3)')}
        text, count = graft_groups('(A:1,(B:0.5,C:2):1);\n', groups)
        self.assertEqual(text, '(A:1,(((B:1,b1:1):2,b2:3):0.5,C:2):1);\n')
        self.assertEqual(count, 1)

    def test_inserted_text_is_not_rescanned(self):
        # The group contains a leaf named like another group's representative.
        groups = {'B': (2, '(B:1,C:1)'), 'C': (2, '(C:1,c1:1)')}
        text, count = graft_groups('(A:1,B:1,C:1);', groups)
        self.assertEqual(text, '(A:1,(B:1,C:1):1,(C:1,c1:1):1);')
        self.assertEqual(count, 2)

    def test_names_that_only_contain_a_representative_are_untouched(self):
        text, _ = graft_groups('(AB:1,B:1,BB:2);', {'B': (2, '(B:1,x:1)')})
        self.assertEqual(text, '(AB:1,(B:1,x:1):1,BB:2);')

    def test_missing_representative_is_an_error(self):
        with self.assertRaises(ValueError):
            graft_groups('(A:1,B:1);', {'Z': (2, '(Z:1,z:1)')})

    def test_group_table_is_validated(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'g.tsv'
            path.write_text('representative\tsize\tnewick\nR\t2\t(R:1,s:1);\n')
            self.assertEqual(read_group_trees(path), {'R': (2, '(R:1,s:1)')})
            path.write_text('representative\tsize\tnewick\nR\t2\t(R:1,s:1)\n')
            with self.assertRaises(ValueError):
                read_group_trees(path)
            path.write_text('taxon\tsize\tnewick\n')
            with self.assertRaises(ValueError):
                read_group_trees(path)


if __name__ == '__main__':
    unittest.main()
