import itertools
import random
import unittest

import numpy as np

from nni_reachability import FullTreeNNI


def random_tree(n, seed):
    rng = random.Random(seed)
    leaves = list(range(n))+[-1]*(n-2)
    edges = [(0, n, 0.), (1, n, 0.), (2, n, 0.)]
    for leaf in range(3, n):
        i = rng.randrange(len(edges))
        u, v, _ = edges[i]
        new = n+leaf-2
        edges[i] = (u, new, 0.)
        edges += [(new, v, 0.), (new, leaf, 0.)]
    return leaves, edges


def nni(leaves, edges, edge, alt):
    u, v, _ = edges[edge]
    sides = [[i for i, (a, b, _) in enumerate(edges) if i != edge and x in (a, b)] for x in (u, v)]
    moved = {sides[0][1]: (u, v), sides[1][alt-1]: (v, u)}
    result = []
    for e, (a, b, t) in enumerate(edges):
        if e in moved:
            before, after = moved[e]
            a = after if a == before else a
            b = after if b == before else b
        result.append((a, b, t))
    return result


class ReachabilityTest(unittest.TestCase):
    def test_all_moves_and_all_quartets(self):
        # Exhaustive single NNI versus the central-path criterion, on 20
        # different full trees; edge lengths are zero deliberately.
        q = np.array(list(itertools.combinations(range(9), 4)))
        for seed in range(20):
            leaves, edges = random_tree(9, seed)
            base = FullTreeNNI(leaves, edges)
            original, hops = base.topology(q)
            changed = np.zeros(len(q), dtype=bool)
            for edge, (u, v, _) in enumerate(edges):
                if leaves[u] >= 0 or leaves[v] >= 0:
                    continue
                for alt in (1, 2):
                    got, _ = FullTreeNNI(leaves, nni(leaves, edges, edge, alt)).topology(q)
                    delta = original != got
                    changed |= delta
                    audit = base.analyze(q, got)
                    np.testing.assert_array_equal(audit['edge'][delta], edge)
                    np.testing.assert_array_equal(audit['alternative'][delta], alt)
                    self.assertTrue(np.all(hops[delta] == 1))
            np.testing.assert_array_equal(changed, hops == 1)
            for desired in ((original+1) % 3, (original+2) % 3):
                audit = base.analyze(q, desired)
                np.testing.assert_array_equal(audit['alternative'] >= 1, hops == 1)

    def test_preserve_full_tree_path(self):
        leaves, edges = random_tree(12, 12)
        base = FullTreeNNI(leaves, edges)
        q = np.array(list(itertools.combinations(range(12), 4)))
        _, hops = base.topology(q)
        # Each quartet induced tree would have one center edge, whereas the
        # complete tree correctly includes longer paths through other taxa.
        self.assertGreater(int(hops.max()), 1)

    def test_malformed(self):
        leaves, edges = random_tree(6, 6)
        with self.assertRaises(ValueError):
            FullTreeNNI(leaves, edges[:-1])
        with self.assertRaises(ValueError):
            FullTreeNNI(leaves, edges).topology([[0, 0, 1, 2]])


if __name__ == '__main__':
    unittest.main()
