"""Objective values and reachability of arbitrary gene partitions.

The benchmark computes these values directly from tree distances and edge splits.

Pseudocode
    For q, sum pair distances within each group and divide by its size
    For pd, sum the branches needed to connect each group
    To check reachability, find the subtree spanning each group
    Reject a group that is too small or shares a subtree node with another group
"""
import numpy as np

from src.input.gene_tree import adjacency, gene_distances, genes_below, rooted


def cluster_costs(tree, groups, objective, d=None):
    """Objective value of each group (q: pairwise sum / size; pd: spanning length)."""
    gene_groups = []
    for group in groups:
        gene_groups.append(set(group))
    if objective == "q":
        if d is None:
            d = gene_distances(tree)
        pos = {}
        for index, gene in enumerate(tree.gene_names):
            pos[gene] = index
        costs = []
        for group in gene_groups:
            ids = []
            for gene in group:
                ids.append(pos[gene])
            pair_distances = d[np.ix_(ids, ids)]
            # The distance matrix contains each pair twice.
            costs.append(float(pair_distances.sum() / 2 / len(ids)))
        return costs
    if objective == "pd":
        below = genes_below(tree)
        costs = []
        for group in gene_groups:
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
    gene_groups = []
    for group in groups:
        members = set(group)
        if len(members) < min_size:
            return False
        gene_groups.append(members)
    adj = adjacency(tree)
    used = [False] * len(tree.parent)
    node_of = {}
    for node in tree.genes:
        node_of[tree.names[node]] = node
    for group in gene_groups:
        children, post = rooted(adj, node_of[next(iter(group))])
        has = [False] * len(tree.parent)
        for v in post:  # v is on the spanning subtree iff its subtree holds a member
            if tree.is_gene[v] and tree.names[v] in group:
                has[v] = True
            else:
                for branch in children[v]:
                    child = branch[0]
                    if has[child]:
                        has[v] = True
                        break
            if has[v]:
                if used[v]:
                    return False
                used[v] = True
    return True
