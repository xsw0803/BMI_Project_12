'''
Set up q-DP and the comparison methods used by the benchmark.

Pseudocode
    function longest_edges(tree, k):
        remove the artificial root split and sort edges longest first
        start with all genes in one group
        for edge in order:
            if it splits a group into two nonempty groups:
                keep both groups
            stop when k groups remain
        return the group labels if there are k groups

    for Ward and UPGMA:
        start with one group per gene and calculate distances along the tree
        use square-root distances for Ward or direct distances for UPGMA
        apply the first gene_count - k merges in the linkage result
        return the group labels

    function treecluster_max(tree, k):
        search gene-pair distances for the smallest threshold giving at most k groups
        return the group labels if there are exactly k groups

    function pd_dp(tree, k):
        charge a branch once if the group has genes on both sides
        run the shared DP solver with these branch costs
    register each method with its minimum group size where applicable
'''

from pathlib import Path
from runpy import run_path
from sysconfig import get_path

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
from treeswift import read_tree_newick

from src.input.gene_tree import gene_distances, genes_below, parse_newick, unrooted_newick
from src.tree_clustering.dp import solve

# Load the TreeCluster script once from the active Python environment.
scripts_folder = Path(get_path("scripts"))
treecluster_path = scripts_folder.joinpath("TreeCluster.py")
treecluster_definitions = run_path(str(treecluster_path))
min_clusters_threshold_max = treecluster_definitions["min_clusters_threshold_max"]


def longest_edges(newick, k):
    tree = parse_newick(newick)

    # Join branches split only by the position of the root.
    unrooted = unrooted_newick(tree)[0]
    tree = parse_newick(unrooted)
    below = genes_below(tree)

    # Try longer edges first. Equal lengths follow the tree's edge order.
    edges = list(range(1, len(tree.parent)))
    edges.sort(key=lambda edge: tree.length[edge], reverse=True)

    # Start with the whole tree as one group.
    groups = [set(tree.gene_names)]

    for edge in edges:
        if len(groups) == k:
            break

        # A cut must leave genes on both sides of the current group.
        for index, group in enumerate(groups):
            inside = group & below[edge]
            outside = group - below[edge]
            if inside and outside:
                groups[index] = inside
                groups.append(outside)
                break

    if len(groups) != k:
        return

    # Number groups by their smallest gene ID.
    labels = {}
    for cluster_id, group in enumerate(sorted(groups, key=min), 1):
        for gene in sorted(group):
            labels[gene] = cluster_id

    return labels


def ward_sqrt(newick, k):
    tree = parse_newick(newick)
    gene_count = len(tree.genes)

    # Start with one group per gene.
    groups = {}
    for index, gene in enumerate(tree.gene_names):
        groups[index] = [gene]

    if k < gene_count:
        tree_distances = gene_distances(tree)

        # Ward needs Euclidean distances. Square roots of tree distances give those.
        sqrt_distances = np.sqrt(tree_distances)

        # Pack the symmetric matrix into one distance per gene pair.
        pair_distances = squareform(sqrt_distances, checks=False)

        # Ward merges the pair with the smallest increase in within-group squared error.
        merges = linkage(pair_distances, method="ward")

        # Each merge removes two groups and creates one new group.
        merges_needed = gene_count - k
        for step, merge in enumerate(merges[:merges_needed]):
            left = groups.pop(int(merge[0]))
            right = groups.pop(int(merge[1]))
            groups[gene_count + step] = left + right

    # Use stable group numbers for the final gene labels.
    labels = {}
    for cluster_id, group in enumerate(sorted(groups.values(), key=min), 1):
        for gene in group:
            labels[gene] = cluster_id

    return labels


def treecluster_max(newick, k):
    tree = parse_newick(newick)
    distances = gene_distances(tree)

    # Use gene-pair distances as candidates for the within-group limit.
    thresholds = {0.0}
    for first in range(len(tree.genes)):
        for second in range(first + 1, len(tree.genes)):
            thresholds.add(float(distances[first, second]))

    thresholds = sorted(thresholds)

    low = 0
    high = len(thresholds) - 1
    best_groups = []
    minimum_support = float("-inf")  # Accept every branch support value.

    # Search for the smallest threshold that gives at most k groups.
    while low <= high:
        middle = (low + high) // 2

        # Allow for rounding when a distance sits exactly at the threshold.
        threshold = thresholds[middle] * (1 + 1e-12)

        # TreeCluster edits the tree, so read a fresh copy for each threshold.
        tree_at_threshold = read_tree_newick(newick)
        groups = min_clusters_threshold_max(tree_at_threshold, threshold, minimum_support)

        if len(groups) <= k:
            # Try a stricter limit when this one gives few enough groups.
            best_groups = groups
            high = middle - 1
        else:
            low = middle + 1

    # The group count can skip over k as the threshold changes.
    if len(best_groups) != k:
        return

    labels = {}
    for cluster_id, group in enumerate(sorted(best_groups, key=min), 1):
        for gene in group:
            labels[gene] = cluster_id

    return labels


def upgma(newick, k):
    tree = parse_newick(newick)
    gene_count = len(tree.genes)

    # Start with one group per gene.
    groups = {}
    for index, gene in enumerate(tree.gene_names):
        groups[index] = [gene]

    if k < gene_count:
        distances = gene_distances(tree)

        # Pack the matrix into the pairwise distances expected by linkage.
        pair_distances = squareform(distances, checks=False)

        # Average linkage merges the pair with the shortest mean distance between groups.
        merges = linkage(pair_distances, method="average")

        # Stop applying merges when k groups remain.
        merges_needed = gene_count - k
        for step, merge in enumerate(merges[:merges_needed]):
            left = groups.pop(int(merge[0]))
            right = groups.pop(int(merge[1]))
            groups[gene_count + step] = left + right

    # Number the groups in the same order as the Ward comparison.
    labels = {}
    for cluster_id, group in enumerate(sorted(groups.values(), key=min), 1):
        for gene in group:
            labels[gene] = cluster_id

    return labels


def pd_dp(tree, k, min_size=2, root=0):
    # Build the branch-length factors for the subtree spanning each group.
    def make_factors(n_genes, final_sizes):
        # Rows count group members on one side. Columns hold the full group size.
        factors = np.zeros((n_genes + 1, len(final_sizes)))

        # Sizes 1 through final_size - 1 place group members on both sides.
        # The factor 1 charges the full edge length once.
        for column, final_size in enumerate(final_sizes):
            factors[1:final_size, column] = 1.0

        return factors

    # Use the same DP and replace its edge cost factors with the PD factors.
    return solve(tree, k, min_size=min_size, root=root, make_factors=make_factors)


# Each entry holds (function, minimum group size). Baselines use None for the size.
METHODS = {
    "q_dp_min2": (solve, 2),
    "pd_dp_min2": (pd_dp, 2),
    "longest_edges": (longest_edges, None),
    "ward_sqrt": (ward_sqrt, None),
    "treecluster_max": (treecluster_max, None),
    "upgma": (upgma, None),
}
