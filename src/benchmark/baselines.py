"""Run four comparison methods on Newick trees.

Pseudocode
    B1 cuts the longest branches that split a group of genes
    B2 and B4 merge the closest groups until k remain
    B3 searches for a TreeCluster threshold that gives k groups
    Return each gene's group number
"""
import sys
import sysconfig

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from src.input.gene_tree import gene_distances, genes_below, parse_newick, unrooted_newick


def longest_edges(newick, k):
    """B1. Cut the longest branches that separate two sets of genes."""
    tree = parse_newick(newick)
    # Join branches split only by the position of the root.
    unrooted = unrooted_newick(tree)[0]
    tree = parse_newick(unrooted)
    below = genes_below(tree)
    edges = list(range(1, len(tree.parent)))
    edges.sort(key=lambda edge: tree.length[edge], reverse=True)

    groups = [set(tree.gene_names)]
    for edge in edges:
        if len(groups) == k:
            break
        for index, group in enumerate(groups):
            inside = group & below[edge]
            outside = group - below[edge]
            if inside and outside:
                groups[index] = inside
                groups.append(outside)
                break
    if len(groups) != k:
        return

    labels = {}
    for cluster_id, group in enumerate(sorted(groups, key=min), 1):
        for gene in sorted(group):
            labels[gene] = cluster_id
    return labels


def ward_sqrt(newick, k):
    """B2. Apply Ward linkage to the square roots of tree distances."""
    tree = parse_newick(newick)
    gene_count = len(tree.genes)
    groups = {}
    for index, gene in enumerate(tree.gene_names):
        groups[index] = [gene]

    if k < gene_count:
        distances = np.sqrt(gene_distances(tree))
        merges = linkage(squareform(distances, checks=False), method="ward")
        for step, merge in enumerate(merges[:gene_count - k]):
            left = groups.pop(int(merge[0]))
            right = groups.pop(int(merge[1]))
            groups[gene_count + step] = left + right

    labels = {}
    for cluster_id, group in enumerate(sorted(groups.values(), key=min), 1):
        for gene in group:
            labels[gene] = cluster_id
    return labels


def treecluster_max(newick, k):
    """B3. Find the smallest TreeCluster max threshold that gives k groups."""
    from treeswift import read_tree_newick

    # TreeCluster is installed as a script by pip.
    scripts_folder = sysconfig.get_path("scripts")
    if scripts_folder not in sys.path:
        sys.path.append(scripts_folder)
    from TreeCluster import min_clusters_threshold_max

    tree = parse_newick(newick)
    distances = gene_distances(tree)
    thresholds = {0.0}
    for first in range(len(tree.genes)):
        for second in range(first + 1, len(tree.genes)):
            thresholds.add(float(distances[first, second]))
    thresholds = sorted(thresholds)

    low = 0
    high = len(thresholds) - 1
    best_groups = []
    while low <= high:
        middle = (low + high) // 2
        # Allow rounding error at positive distances. TreeCluster changes its input tree.
        threshold = thresholds[middle] * (1 + 1e-12)
        groups = min_clusters_threshold_max(read_tree_newick(newick), threshold, -float("inf"))
        if len(groups) <= k:
            best_groups = groups
            high = middle - 1
        else:
            low = middle + 1
    if len(best_groups) != k:
        return

    labels = {}
    for cluster_id, group in enumerate(sorted(best_groups, key=min), 1):
        for gene in group:
            labels[gene] = cluster_id
    return labels


def upgma(newick, k):
    """B4. Apply average linkage to tree distances."""
    tree = parse_newick(newick)
    gene_count = len(tree.genes)
    groups = {}
    for index, gene in enumerate(tree.gene_names):
        groups[index] = [gene]

    if k < gene_count:
        distances = gene_distances(tree)
        merges = linkage(squareform(distances, checks=False), method="average")
        for step, merge in enumerate(merges[:gene_count - k]):
            left = groups.pop(int(merge[0]))
            right = groups.pop(int(merge[1]))
            groups[gene_count + step] = left + right

    labels = {}
    for cluster_id, group in enumerate(sorted(groups.values(), key=min), 1):
        for gene in group:
            labels[gene] = cluster_id
    return labels
