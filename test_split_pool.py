import unittest

from split_pool import SplitPool
from test_tree_regions import tree
from tree_regions import _Rooted


class SplitPoolTest(unittest.TestCase):
    def test_recombines_compatible_splits_and_preserves_first_on_ties(self):
        labels = list('ABCDEFGH')
        first = tree('(((A,B),C),D,((E,F),(G,H)));')
        other = tree('(((A,C),B),D,((E,G),(F,H)));')
        target = tree('(((A,B),C),D,((E,G),(F,H)));')
        desired = _Rooted(target, labels).splits
        pool = SplitPool([first, other], labels)
        def score(a, b, outside):
            return int((a | b) in desired)
        result, value = pool.optimize(score)
        self.assertEqual(_Rooted(tree(result), labels).splits, desired)
        self.assertEqual(value, len(desired))
        result, value = pool.optimize(lambda a, b, c: 0)
        self.assertEqual(_Rooted(tree(result), labels).splits, _Rooted(first, labels).splits)
        self.assertEqual(value, 0)

    def test_fails_for_unmatched_or_unresolved_inputs(self):
        with self.assertRaises(ValueError):
            SplitPool([tree('(A,B,C,D);')], list('ABCD'))
        with self.assertRaises(ValueError):
            SplitPool([tree('((A,B),C,X);')], list('ABCD'))


if __name__ == '__main__':
    unittest.main()
