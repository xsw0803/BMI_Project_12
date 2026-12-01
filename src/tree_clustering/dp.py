'''
Exact k-cluster edge-cut partition of a gene tree by dynamic programming.

Each state (j, a, n) stores the number of finished groups, the number of
genes in the open group so far, and the final size of that open group.
The cost is the sum of within-group pair distances divided by each group's size.

Pseudocode
    function SOLVE(tree, k, m, root):
        N <- number of genes
        if k < 1 or m < 1 or k * m > N:
            return None
        sizes <- m through N - (k - 1) * m
        factors[a, n] <- a * (n - a) / n for n in sizes and 0 <= a <= n
        result <- FORWARD_DP(tree, root, k, m, sizes, factors)
        if result is None:
            return None
        root_size, cost, steps <- result
        groups, cuts <- BACKTRACK(root, k, root_size, steps)
        return labels from groups, cuts, cost
'''

import numpy as np

from src.input.gene_tree import label_components
from src.tree_clustering.backtrack import backtrack
from src.tree_clustering.forward_dp import forward_dp


def q_edge_factors(n_genes, final_sizes):
    # Give each kept edge its share of the within-group pair distances.
    factors = np.zeros((n_genes + 1, len(final_sizes)))

    # Each pair on opposite sides contributes this edge to its path.
    for column, final_size in enumerate(final_sizes):
        for open_size in range(1, final_size):
            pairs = open_size * (final_size - open_size)
            factors[open_size, column] = pairs / final_size

    return factors


def solve(tree, k, min_size=2, root=0, make_factors=q_edge_factors):
    # Return labels, cuts and cost, using within-group distances by default.
    n_genes = len(tree.genes)
    if k < 1 or min_size < 1 or k * min_size > n_genes:
        return

    # Leave at least min_size genes for each of the other k - 1 groups.
    max_size = n_genes - (k - 1) * min_size
    final_sizes = np.arange(min_size, max_size + 1)
    factors = make_factors(n_genes, final_sizes)

    result = forward_dp(tree, root, k, min_size, final_sizes, factors)
    if result is None:
        return

    root_size, cost, steps = result
    components, cut_edges = backtrack(tree, root, k, min_size, root_size, steps)
    return {
        "labels": label_components(tree, components),
        "cut_edges": cut_edges,
        "cost": cost,
    }
