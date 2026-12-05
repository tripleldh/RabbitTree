"""Exact single-NNI reachability on the FULL unrooted binary input tree.

This is a topology diagnostic, not an inference score. Unit edge lengths count
original edges: restricting to the evaluated leaves first would change the
question. Zero branch lengths are not collapsed.
"""
from collections import defaultdict

import numpy as np


class FullTreeNNI:
    def __init__(self, leaves, edges):
        self.leaves = list(leaves)
        self.edges = [(int(u), int(v)) for u, v, *_ in edges]
        n = len(leaves)
        self.adj = [[] for _ in leaves]
        if len(edges) != n-1:
            raise ValueError('Require a tree')
        for e, (u, v) in enumerate(self.edges):
            if not 0 <= u < n or not 0 <= v < n or u == v:
                raise ValueError('Invalid edge')
            self.adj[u].append((v, e)); self.adj[v].append((u, e))
        leaf_ids = [x for x in leaves if x >= 0]
        if sorted(leaf_ids) != list(range(len(leaf_ids))) or len(leaf_ids) < 4:
            raise ValueError('Unique consecutive leaf indices required')
        if any(len(a) != (1 if leaves[u] >= 0 else 3) for u, a in enumerate(self.adj)):
            raise ValueError('Full unrooted binary tree required')
        root = next(u for u, x in enumerate(leaves) if x < 0)
        parent = np.full(n, -1, dtype=np.int32)
        depth = np.zeros(n, dtype=np.int32)
        parent[root] = root
        order = [root]
        for u in order:
            for v, _ in self.adj[u]:
                if v == parent[u]:
                    continue
                if parent[v] >= 0:
                    raise ValueError('Cycle')
                parent[v] = u; depth[v] = depth[u]+1; order.append(v)
        if len(order) != n:
            raise ValueError('Disconnected tree')
        up = [parent]
        for _ in range(max(1, n.bit_length())):
            up.append(up[-1][up[-1]])
        self.up = np.array(up)
        self.depth = depth
        self.node_of_leaf = np.empty(len(leaf_ids), dtype=np.int32)
        for u, x in enumerate(leaves):
            if x >= 0:
                self.node_of_leaf[x] = u
        self.edge_of = {frozenset((u, v)): e for e, (u, v) in enumerate(self.edges)}
        self.port_cache = {}

    def lca(self, a, b):
        a, b = np.broadcast_arrays(np.asarray(a, dtype=np.int32), np.asarray(b, dtype=np.int32))
        a, b = a.copy(), b.copy()
        swap = self.depth[a] < self.depth[b]
        a, b = np.where(swap, b, a), np.where(swap, a, b)
        diff = self.depth[a]-self.depth[b]
        for k in range(len(self.up)):
            a = np.where((diff >> k) & 1, self.up[k, a], a)
        for k in reversed(range(len(self.up))):
            different = self.up[k, a] != self.up[k, b]
            a, b = np.where(different, self.up[k, a], a), np.where(different, self.up[k, b], b)
        return np.where(a == b, a, self.up[0, a])

    def distance(self, a, b):
        return self.depth[a]+self.depth[b]-2*self.depth[self.lca(a, b)]

    def median(self, a, b, c):
        candidates = np.stack((self.lca(a, b), self.lca(a, c), self.lca(b, c)), axis=-1)
        return np.take_along_axis(candidates, self.depth[candidates].argmax(axis=-1)[..., None], axis=-1)[..., 0]

    def topology(self, quartet_leaf_ids):
        q = np.asarray(quartet_leaf_ids, dtype=np.int32)
        if q.ndim != 2 or q.shape[1] != 4 or np.any(q < 0) or np.any(q >= len(self.node_of_leaf)):
            raise ValueError('Quartets must contain four valid leaf indices')
        if np.any(np.diff(np.sort(q, axis=1), axis=1) == 0):
            raise ValueError('Distinct quartet leaves required')
        a, b, c, d = self.node_of_leaf[q].T
        sums = np.stack((self.distance(a, b)+self.distance(c, d),
                         self.distance(a, c)+self.distance(b, d),
                         self.distance(a, d)+self.distance(b, c)), axis=1)
        best = sums.argmin(axis=1)
        ordered = np.sort(sums, axis=1)
        if np.any(ordered[:, 1] != ordered[:, 2]) or np.any(ordered[:, 0] == ordered[:, 1]):
            raise AssertionError('Binary unit-edge tree must resolve every quartet')
        gap = ordered[:, 1]-ordered[:, 0]
        if np.any(gap % 2):
            raise AssertionError('Quartet central path must have integral edge count')
        return best, gap//2

    def ports(self, edge):
        """Leaf ports in the same order as native Tree::neighborhoods()."""
        if edge in self.port_cache:
            return self.port_cache[edge]
        u, v = self.edges[edge]
        if self.leaves[u] >= 0 or self.leaves[v] >= 0:
            raise ValueError('Internal edge required')
        port = np.full(len(self.node_of_leaf), -1, dtype=np.int8)
        p = 0
        for core in (u, v):
            for outer, e in self.adj[core]:
                if e == edge:
                    continue
                stack = [(outer, core)]
                while stack:
                    x, parent = stack.pop()
                    if self.leaves[x] >= 0:
                        port[self.leaves[x]] = p
                    stack.extend((y, x) for y, _ in self.adj[x] if y != parent)
                p += 1
        assert p == 4 and np.all(port >= 0)
        self.port_cache[edge] = port
        return port

    def analyze(self, quartet_leaf_ids, desired):
        q = np.asarray(quartet_leaf_ids, dtype=np.int32)
        desired = np.asarray(desired, dtype=np.int8)
        current, hops = self.topology(q)
        if desired.shape != current.shape or np.any(desired < 0) or np.any(desired > 2):
            raise ValueError('Resolved desired quartets required')
        edge = np.full(len(q), -1, dtype=np.int32)
        alternative = np.full(len(q), -1, dtype=np.int8)
        by_edge = defaultdict(list)
        for resolution, order in enumerate(((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 2, 1))):
            ix = np.flatnonzero((hops == 1) & (current != desired) & (current == resolution))
            if not len(ix):
                continue
            a, b, c, d = self.node_of_leaf[q[ix]][:, order].T
            left, right = self.median(a, b, c), self.median(c, d, a)
            assert np.all(self.distance(left, right) == 1)
            for j, x, y in zip(ix, left, right):
                edge[j] = self.edge_of[frozenset((int(x), int(y)))]
                by_edge[int(edge[j])].append(int(j))
        for e, ix in by_edge.items():
            p = self.ports(e)[q[ix]]
            assert np.all(np.sort(p, axis=1) == np.arange(4))
            # Native alt 1 pairs ports 0/2; alt 2 pairs ports 0/3.
            for alt, sides in ((1, np.array([0, 1, 0, 1])), (2, np.array([0, 1, 1, 0]))):
                group = sides[p]
                got = (group[:, 1:] == group[:, :1]).argmax(axis=1)
                for j, r in zip(ix, got):
                    if r == desired[j]:
                        assert alternative[j] < 0
                        alternative[j] = alt
        assert np.all((alternative >= 1) == ((hops == 1) & (current != desired)))
        return dict(current=current, internal_edges=hops, edge=edge, alternative=alternative)
