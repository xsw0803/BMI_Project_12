"""Random trees and brute-force enumeration used as independent references in tests."""
from __future__ import annotations

import random
from itertools import combinations

from treecut.tree_io import Tree


def random_newick(rng: random.Random, n_leaves: int, p_multi: float = 0.25,
                  p_zero: float = 0.15, p_unary: float = 0.1, digits: int = 4) -> str:
    def blen() -> str:
        return "0" if rng.random() < p_zero else str(round(rng.expovariate(1.0), digits))

    def build(leaves: list[str]) -> str:
        if len(leaves) == 1:
            s = leaves[0]
        else:
            parts = 3 if len(leaves) >= 3 and rng.random() < p_multi else 2
            leaves = leaves[:]
            rng.shuffle(leaves)
            cuts = sorted(rng.sample(range(1, len(leaves)), parts - 1))
            bounds = [0] + cuts + [len(leaves)]
            s = "(" + ",".join(f"{build(leaves[a:b])}:{blen()}"
                               for a, b in zip(bounds, bounds[1:])) + ")"
        if rng.random() < p_unary:
            s = f"({s}:{blen()})"
        return s

    return build([f"g{i:03d}" for i in range(n_leaves)]) + ";"


def all_partitions(tree: Tree, k: int) -> set[frozenset[frozenset[str]]]:
    """Every gene partition reachable by deleting k-1 edges (each part gene-bearing)."""
    edges = range(1, len(tree.parent))
    found = set()
    for cut in combinations(edges, k - 1):
        root = list(range(len(tree.parent)))

        def find(x: int) -> int:
            while root[x] != x:
                root[x] = root[root[x]]
                x = root[x]
            return x

        cut = set(cut)
        for v in edges:
            if v not in cut:
                root[find(v)] = find(tree.parent[v])
        groups: dict[int, set[str]] = {}
        for g in tree.genes:
            groups.setdefault(find(g), set()).add(tree.names[g])
        if len(groups) == k:
            found.add(frozenset(frozenset(s) for s in groups.values()))
    return found


def as_partition(labels: dict[str, int]) -> frozenset[frozenset[str]]:
    groups: dict[int, set[str]] = {}
    for g, c in labels.items():
        groups.setdefault(c, set()).add(g)
    return frozenset(frozenset(s) for s in groups.values())
