"""Reference-free decomposition of two unrooted topologies at shared splits.

Contracting every nonshared internal edge gives the same unresolved scaffold.
Each multifurcation can be resolved using either input, independently of the
other multifurcations. Branch lengths are intentionally not transferred: a
mixed output is a topology diagnostic, not a distance-placement backbone.
"""
from collections import Counter

import numpy as np


class _Rooted:
    def __init__(self, tree, labels):
        nodes = list(tree.preorder_node_iter())
        ids = {node: i for i, node in enumerate(nodes)}
        adj = {i: set() for i in range(len(nodes))}
        leaves = {}
        for node, u in ids.items():
            if node.is_leaf():
                leaves[u] = node.taxon.label
            if node.parent_node is not None:
                v = ids[node.parent_node]
                adj[u].add(v)
                adj[v].add(u)
        if Counter(leaves.values()) != Counter(labels):
            raise ValueError('Trees must have the same unique leaf set')
        # A Newick root of degree two is a representation artifact, not a
        # topological edge to retain or a zero-length edge to collapse.
        for u in list(adj):
            if u not in leaves and len(adj[u]) == 2:
                a, b = adj.pop(u)
                adj[a].remove(u)
                adj[b].remove(u)
                adj[a].add(b)
                adj[b].add(a)
        if any(len(v) < 3 for u, v in adj.items() if u not in leaves):
            raise ValueError('Unexpected internal node of degree below three')
        leaf_id = {label: i for i, label in enumerate(labels)}
        anchor = next(u for u, label in leaves.items() if label == labels[0])
        parents, order, stack = {anchor: None}, [], [anchor]
        while stack:
            u = stack.pop()
            order.append(u)
            for v in adj[u]:
                if v == parents[u]:
                    continue
                if v in parents:
                    raise ValueError('Input graph is not a tree')
                parents[v] = u
                stack.append(v)
        if len(order) != len(adj):
            raise ValueError('Disconnected input tree')
        self.children = {u: [v for v in adj[u] if v != parents[u]] for u in order}
        self.masks = {}
        for u in reversed(order):
            mask = (1 << leaf_id[leaves[u]]) if u in leaves else 0
            for v in self.children[u]:
                mask |= self.masks[v]
            self.masks[u] = mask
        self.node_for_mask = {mask: u for u, mask in self.masks.items()}
        if len(self.node_for_mask) != len(self.masks):
            raise ValueError('Repeated rooted cluster after degree-two suppression')
        self.splits = {m for m in self.masks.values() if 1 < m.bit_count() < len(labels)-1}


def _tokens(local):
    if isinstance(local, int):
        return [local]
    return [x for child in local for x in _tokens(child)]


class SharedRegions:
    """Two legal resolutions of each node of the shared-split scaffold.

    Leaf ordering determines only canonical IDs and an artificial root anchor;
    neither a reference tree nor its leaf subset is used in decomposition.
    """
    def __init__(self, before, after, labels):
        self.labels = tuple(labels)
        if len(labels) < 4 or len(set(labels)) != len(labels):
            raise ValueError('At least four unique leaves are required')
        self.full = (1 << len(labels))-1
        self.root = self.full ^ 1
        rooted = [_Rooted(t, labels) for t in (before, after)]
        self.input_splits = [t.splits for t in rooted]
        self.shared = rooted[0].splits & rooted[1].splits
        self.clusters = self.shared | {self.root}
        self.ordered = sorted(self.clusters, key=lambda m: (m.bit_count(), m))
        self.ids = {m: i for i, m in enumerate(self.ordered)}
        self.locals = [{}, {}]
        self.ports = {}
        for variant, t in enumerate(rooted):
            def expand(u, region):
                mask = t.masks[u]
                if mask != region and (mask in self.shared or mask.bit_count() == 1):
                    return mask
                return tuple(expand(v, region) for v in
                             sorted(t.children[u], key=lambda v: t.masks[v]))
            for region in self.ordered:
                local = expand(t.node_for_mask[region], region)
                self.locals[variant][region] = local
                ports = (self.full ^ region,) + tuple(sorted(_tokens(local)))
                if len(set(ports)) != len(ports):
                    raise AssertionError('Repeated boundary port')
                if sum(ports) != self.full:
                    raise AssertionError('Boundary ports do not partition the input leaves')
                if variant:
                    if ports != self.ports[region]:
                        raise AssertionError('Input trees disagree on the shared scaffold')
                else:
                    self.ports[region] = ports
        self.variable = [m for m in self.ordered if
                         self.locals[0][m] != self.locals[1][m]]
        assert all(len(self.ports[m]) >= 4 for m in self.variable)

    def owners(self, reference_labels, quartets):
        """Assign a quartet to its unique variable scaffold vertex, if any.

        Four distinct incident ports are necessary and sufficient for a
        resolution at that vertex to affect the quartet. Resolutions at other
        vertices cannot alter it. Some assigned quartets nevertheless have
        identical resolutions in the two supplied input trees.
        """
        lookup = {label: i for i, label in enumerate(self.labels)}
        bits = [1 << lookup[label] for label in reference_labels]
        quartets = np.asarray(quartets, dtype=np.int64)
        if quartets.ndim != 2 or quartets.shape[1] != 4:
            raise ValueError('Quartets must have shape (N, 4)')
        owner = np.full(len(quartets), -1, dtype=np.int32)
        for region in self.variable:
            port_of = np.array([next(i for i, port in enumerate(self.ports[region])
                                    if port & bit) for bit in bits], dtype=np.int32)
            p = np.sort(port_of[quartets], axis=1)
            affected = (np.diff(p, axis=1) != 0).all(axis=1)
            if np.any(owner[affected] != -1):
                raise AssertionError('A quartet cannot depend on two shared-scaffold regions')
            owner[affected] = self.ids[region]
        return owner

    def newick(self, selected_after=()):
        """Assemble a full-leaf topology, replacing only the selected regions."""
        chosen = set(selected_after)
        if not chosen <= set(self.ids.values()):
            raise ValueError('Unknown region ID')

        def quote(label):
            return "'" + label.replace("'", "''") + "'"

        def region_text(region):
            def render(local):
                if isinstance(local, int):
                    if local.bit_count() == 1:
                        return quote(self.labels[local.bit_length()-1])
                    return region_text(local)
                return '(' + ','.join(render(x) for x in local) + ')'
            return render(self.locals[int(self.ids[region] in chosen)][region])

        body = region_text(self.root)
        # Emit a degree >= 3 root, attaching the unchanged anchor leaf.
        return body[:-1] + ',' + quote(self.labels[0]) + ');\n'

    def metadata(self):
        rows = []
        for region in self.variable:
            rows.append(dict(region_id=self.ids[region], cluster_mask=hex(region),
                             boundary_port_masks=[hex(p) for p in self.ports[region]],
                             boundary_port_leaf_counts=[p.bit_count() for p in self.ports[region]],
                             ports=len(self.ports[region]),
                             nonshared_internal_edges_per_binary_resolution=len(self.ports[region])-3))
        return rows
