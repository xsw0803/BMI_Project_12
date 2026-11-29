"""Objective values and reachability of arbitrary gene partitions.

The benchmark computes these values directly from tree distances and edge splits.

Pseudocode
    For q, sum pair distances within each group and divide by its size
    For pd, sum the branches needed to connect each group
    To check reachability, find the subtree spanning each group
    Reject a group that is too small or shares a subtree node with another group
"""
import numpy as np

from src.dataset_io.tree_io import adjacency, gene_distances, genes_below, rooted


def cluster_costs(tree, groups, objective, d=None):
    """Objective value of each group (q: pairwise sum / size; pd: spanning length)."""
    groups = [set(g) for g in groups]
    if objective == "q":
        d = gene_distances(tree) if d is None else d
        pos = {name: i for i, name in enumerate(tree.gene_names)}
        costs = []
        for group in groups:
            ids = [pos[gene] for gene in group]
            pair_distances = d[np.ix_(ids, ids)]
            # The distance matrix contains each pair twice.
            costs.append(float(pair_distances.sum() / 2 / len(ids)))
        return costs
    if objective == "pd":
        below = genes_below(tree)
        costs = []
        for group in groups:
            lengths = []
            for node in range(1, len(tree.parent)):
                genes_on_one_side = len(group & below[node])
                if 0 < genes_on_one_side < len(group):
                    lengths.append(tree.length[node])
            costs.append(sum(lengths))
        return costs
    raise ValueError(f"unknown objective {objective}")


def partition_cost(tree, groups, objective, d=None):
    return float(sum(cluster_costs(tree, groups, objective, d)))


def is_reachable(tree, groups, min_size=1):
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
