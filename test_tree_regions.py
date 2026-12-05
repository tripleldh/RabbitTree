"""Exhaustive small-tree checks for reference-free common-split mixing."""
import itertools
import random
import unittest

import dendropy
import numpy as np

from tree_regions import SharedRegions, _Rooted


def tree(text):
    return dendropy.Tree.get(data=text, schema='newick', rooting='force-unrooted',
                            preserve_underscores=True)


def predictions(t, labels, quartets):
    # Independent DendroPy pairwise paths, not the region implementation.
    namespace = t.taxon_namespace
    distances = t.phylogenetic_distance_matrix()
    d = np.array([[distances.path_edge_count(namespace.get_taxon(label=a),
                                            namespace.get_taxon(label=b))
                   for b in labels] for a in labels])
    a, b, c, e = quartets.T
    s = np.stack((d[a,b]+d[c,e], d[a,c]+d[b,e], d[a,e]+d[b,c]), axis=1)
    return np.where((s == s.min(axis=1)[:,None]).sum(axis=1) == 1, s.argmin(axis=1), -1)


class TestSharedRegions(unittest.TestCase):
    def check_pair(self, a, b, labels, seed=7):
        regions = SharedRegions(tree(a), tree(b), labels)
        quartets = np.array(list(itertools.combinations(range(len(labels)), 4)))
        pa, pb = [predictions(tree(t), labels, quartets) for t in (a,b)]
        owner = regions.owners(labels, quartets)
        self.assertTrue(np.all(owner[pa != pb] >= 0))
        self.assertEqual(_Rooted(tree(regions.newick()), labels).splits, regions.input_splits[0])
        all_ids = [regions.ids[m] for m in regions.variable]
        self.assertEqual(_Rooted(tree(regions.newick(all_ids)), labels).splits, regions.input_splits[1])
        rng = random.Random(seed)
        for _ in range(16):
            chosen = [i for i in all_ids if rng.random() < .5]
            mixed = tree(regions.newick(chosen))
            expected = np.where(np.isin(owner, chosen), pb, pa)
            np.testing.assert_array_equal(predictions(mixed, labels, quartets), expected)
            splits = _Rooted(mixed, labels).splits
            self.assertTrue(regions.shared <= splits)
            self.assertTrue(splits <= regions.input_splits[0] | regions.input_splits[1])
        return regions, quartets, pa, pb, owner

    def test_independent_regions(self):
        labels = list('abcdefghijkl')
        a = '(((a,b),(c,d)),((e,f),(g,h)),((i,j),(k,l)));'
        b = '(((a,c),(b,d)),((e,g),(f,h)),((i,k),(j,l)));'
        r, q, pa, pb, owner = self.check_pair(a, b, labels)
        self.assertEqual(len(r.variable), 3)
        chosen = [r.ids[r.variable[0]], r.ids[r.variable[2]]]
        truth = predictions(tree(r.newick(chosen)), labels, q)
        self.assertGreater(int((pa != truth).sum()), 0)
        self.assertGreater(int((pb != truth).sum()), 0)
        got = []
        for m in r.variable:
            rid = r.ids[m]
            mask = owner == rid
            if (pb[mask] != truth[mask]).sum() < (pa[mask] != truth[mask]).sum():
                got.append(rid)
        np.testing.assert_array_equal(predictions(tree(r.newick(got)), labels, q), truth)

    def test_polytomy_and_rooting(self):
        self.check_pair('(a,b,c,d,e,f);', '(((a,b),(c,d)),(e,f));', list('abcdef'))
        r, *_ = self.check_pair('((a,b),(c,(d,e)));', '(a,b,(c,(d,e)));', list('abcde'))
        self.assertEqual(r.variable, [])

    def test_random_small_trees(self):
        rng = random.Random(20261205)
        for repeat in range(24):
            labels = [f'x{i}' for i in range(5+repeat%4)]
            def random_tree():
                pool = labels[:]
                while len(pool) > 3:
                    a = pool.pop(rng.randrange(len(pool)))
                    b = pool.pop(rng.randrange(len(pool)))
                    pool.append(f'({a},{b})')
                return '('+','.join(pool)+');'
            self.check_pair(random_tree(), random_tree(), labels, seed=repeat)

    def test_missing_duplicate_and_unknown_regions(self):
        a = tree('((a,b),(c,d));')
        with self.assertRaises(ValueError):
            SharedRegions(a, tree('((a,b),(c,e));'), list('abcd'))
        with self.assertRaises(ValueError):
            SharedRegions(a, a, list('abcc'))
        r = SharedRegions(a, a, list('abcd'))
        with self.assertRaises(ValueError):
            r.newick([9999])


if __name__ == '__main__':
    unittest.main()
