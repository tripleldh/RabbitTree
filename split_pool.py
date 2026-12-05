"""Optimize an additive internal-node score using splits from complete input trees."""
from tree_regions import _Rooted


class SplitPool:
    """Search every binary topology constructible from the supplied unrooted splits.

    Rooting at labels[0] gives each split a unique side. A legal parent cluster
    is the disjoint union of two legal child clusters. This permits transitions
    between source trees within a single region of their strict consensus.
    """
    def __init__(self, trees, labels):
        self.labels = tuple(labels)
        n = len(self.labels)
        if n < 4 or len(set(self.labels)) != n:
            raise ValueError('At least four unique labels are required')
        split_sets = [_Rooted(t, self.labels).splits for t in trees]
        if not split_sets or any(len(s) != n-3 for s in split_sets):
            raise ValueError('Full binary input trees required')
        self.first = split_sets[0]
        self.splits = set.union(*split_sets)
        self.full = (1 << n) - 1
        self.root = self.full ^ 1
        clusters = self.splits | {1 << i for i in range(1, n)} | {self.root}
        ordered = sorted(clusters, key=lambda s: (s.bit_count(), s))
        self.children = {}
        for index, parent in enumerate(ordered):
            if parent.bit_count() == 1:
                continue
            pivot = parent & -parent
            partitions = []
            for i in range(index):
                left = ordered[i]
                if left & pivot and left & parent == left:
                    right = parent ^ left
                    if right in clusters:
                        partitions.append((left, right))
            if not partitions:
                raise ValueError('A candidate cluster has no binary resolution')
            self.children[parent] = partitions

    def optimize(self, score):
        """Maximize the sum of score(left, right, outside); ties favor the first tree."""
        best = {1 << i: (0, 0) for i in range(1, len(self.labels))}
        chosen = {}
        for parent, partitions in self.children.items():
            outside = self.full ^ parent
            for a, b in partitions:
                value = (score(a, b, outside) + best[a][0] + best[b][0],
                         best[a][1] + best[b][1] + int(parent in self.first))
                if parent not in best or value > best[parent]:
                    best[parent] = value
                    chosen[parent] = (a, b)
        return self._newick(chosen), best[self.root][0]

    def _newick(self, chosen):
        # The artificial root has three incident branches, one of them the anchor leaf.
        def quote(label):
            return "'" + label.replace("'", "''") + "'"

        a, b = chosen[self.root]
        stack = [');\n', quote(self.labels[0]), ',', b, ',', a, '(']
        output = []
        while stack:
            item = stack.pop()
            if isinstance(item, str):
                output.append(item)
            elif item in chosen:
                lchild, rchild = chosen[item]
                stack.extend((')', rchild, ',', lchild, '('))
            else:
                output.append(quote(self.labels[item.bit_length()-1]))
        return ''.join(output)
