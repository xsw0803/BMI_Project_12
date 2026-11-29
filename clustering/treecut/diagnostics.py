"""Objective values and reachability of arbitrary gene partitions.

Computed directly from pairwise distances / edge bipartitions, independently of the DP's
edge decomposition. Used by the CLI (per-cluster costs) and by the benchmark (cost of the
true partition, error attribution).
"""
from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from treecut.tree_io import Tree, adjacency, gene_distances, genes_below, rooted


def cluster_costs(tree: Tree, groups: Iterable[Iterable[str]], objective: str,
                  d: np.ndarray | None = None) -> list[float]:
    """Objective value of each group (q: pairwise sum / size; pd: spanning length)."""
    groups = [set(g) for g in groups]
    if objective == "q":
        d = gene_distances(tree) if d is None else d
        pos = {name: i for i, name in enumerate(tree.gene_names)}
        out = []
        for grp in groups:
            ids = [pos[g] for g in grp]
            out.append(float(d[np.ix_(ids, ids)].sum() / 2 / len(ids)))
        return out
    if objective == "pd":
        below = genes_below(tree)
        return [sum(tree.length[v] for v in range(1, len(tree.parent))
                    if 0 < len(grp & below[v]) < len(grp)) for grp in groups]
    raise ValueError(f"unknown objective {objective!r}")


def partition_cost(tree: Tree, groups: Iterable[Iterable[str]], objective: str,
                   d: np.ndarray | None = None) -> float:
    return float(sum(cluster_costs(tree, groups, objective, d)))


def is_reachable(tree: Tree, groups: Iterable[Iterable[str]], min_size: int = 1) -> bool:
    """True iff deleting edges can produce exactly these gene groups.

    Equivalent condition: the minimal subtrees spanning each group are pairwise
    vertex-disjoint, and every group has at least `min_size` genes.
    """
    groups = [set(g) for g in groups]
    if any(len(g) < min_size for g in groups):
        return False
    adj = adjacency(tree)
    used = [False] * len(tree.parent)
    node_of = {tree.names[v]: v for v in tree.genes}
    for grp in groups:
        children, post = rooted(adj, node_of[next(iter(grp))])
        has = [False] * len(tree.parent)
        for v in post:  # v is on the spanning subtree iff its subtree holds a member
            has[v] = (tree.is_gene[v] and tree.names[v] in grp) or any(
                has[c] for c, _, _ in children[v])
            if has[v]:
                if used[v]:
                    return False
                used[v] = True
    return True
