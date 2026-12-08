"""Hang Sketch-group subtrees at their representatives in a refined tree.

`rabbittree --group-resolution ... --stage groups` writes group_trees.tsv with
one rooted Newick per multi-member group. The tree of representatives (after
likelihood refinement) holds one leaf per group; each such leaf is replaced by
its group's subtree and keeps its own branch as the branch that carries the
whole group. Only labels directly after '(' or ',' are leaves, so inserted
text is never rescanned.
"""
import argparse
import re
from pathlib import Path

LEAF = re.compile(r'(?<=[(,])(\s*)([^\s(),:;\[\]]+)')


def read_group_trees(path):
    groups = {}
    with open(path) as stream:
        header = next(stream).rstrip('\n').split('\t')
        if header != ['representative', 'size', 'newick']:
            raise ValueError(f'Unexpected group tree header in {path}')
        for line in stream:
            representative, size, newick = line.rstrip('\n').split('\t')
            newick = newick.strip()
            if not newick.endswith(';'):
                raise ValueError(f'Group tree of {representative} is not terminated')
            groups[representative] = (int(size), newick[:-1])
    return groups


def graft_groups(tree_text, groups):
    """Return (new Newick text, number of grafted groups)."""
    used = set()

    def replace(match):
        label = match.group(2)
        if label in groups:
            used.add(label)
            return match.group(1) + groups[label][1]
        return match.group(0)

    grafted = LEAF.sub(replace, tree_text)
    missing = set(groups) - used
    if missing:
        raise ValueError(f'{len(missing)} group representatives are not leaves of the tree, e.g. {sorted(missing)[:3]}')
    return grafted, len(used)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tree', type=Path, required=True, help='Tree of representatives')
    p.add_argument('--group-trees', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    text, count = graft_groups(args.tree.read_text(), read_group_trees(args.group_trees))
    args.output.write_text(text if text.endswith('\n') else text + '\n')
    print(f'grafted {count} groups')


if __name__ == '__main__':
    main()
