"""Comparison methods. Each takes only the tree (and k) and returns gene -> cluster id.

B1 longest_edges   cut the k-1 longest edges of the unrooted tree that keep every
                   part gene-bearing
B2 ward_sqrt       Ward linkage on sqrt(path distance). Tree path distances are squared
                   Euclidean, so this greedily minimises the same compactness objective
                   as q-DP without edge-cut or minimum-size constraints
B3 treecluster_max TreeCluster 1.0.5 "max" mode (Balaban et al. 2019); the threshold is
                   bisected over the pairwise distances to obtain exactly k clusters
B4 upgma           UPGMA (average linkage) on path distance without a topology constraint

Pseudocode
    B1 orders branches by length and keeps cuts that split gene groups
    B2 and B4 build a distance matrix and merge groups until k remain
    B3 searches TreeCluster thresholds for one that gives k groups
    Give each gene the ID of its group
"""
import importlib.util
import sysconfig
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from src.dataset_io.tree_io import gene_distances, parse_newick, unrooted_newick


class KUnattainable(RuntimeError):
    """The method cannot produce exactly k clusters on this tree."""


class _UnionFind:
    def __init__(self, n):
        self.root = list(range(n))

    def find(self, x):
        while self.root[x] != x:
            self.root[x] = self.root[self.root[x]]
            x = self.root[x]
        return x

    def union(self, a, b):
        self.root[self.find(a)] = self.find(b)


def _groups_after_cuts(tree, cuts):
    uf = _UnionFind(len(tree.parent))
    for v in range(1, len(tree.parent)):
        if v not in cuts:
            uf.union(v, tree.parent[v])
    groups = {}
    for gene in tree.genes:
        cluster = uf.find(gene)
        if cluster not in groups:
            groups[cluster] = []
        groups[cluster].append(tree.names[gene])
    return groups


def _as_labels(groups):
    ordered = sorted(groups, key=min)
    labels = {}
    for cluster_id, group in enumerate(ordered, 1):
        for gene in group:
            labels[gene] = cluster_id
    return labels


def longest_edges(newick, k):
    """B1. Degree-2 vertices are suppressed first, so rooting cannot split an edge."""
    tree = parse_newick(newick)
    unrooted, _ = unrooted_newick(tree)
    tree = parse_newick(unrooted)
    order = sorted(range(1, len(tree.parent)), key=lambda edge: (-tree.length[edge], edge))
    cuts = set()
    for edge in order:
        if len(cuts) == k - 1:
            break
        candidate = _groups_after_cuts(tree, cuts | {edge})
        if len(candidate) == len(cuts) + 2:
            cuts.add(edge)
    groups = list(_groups_after_cuts(tree, cuts).values())
    if len(groups) != k:
        raise KUnattainable(f"only {len(groups)} legal parts")
    return _as_labels(groups)


def _first_merges(newick, k, method, sqrt):
    """Apply the first N-k merges of a scipy linkage, which always leaves exactly k clusters."""
    tree = parse_newick(newick)
    names = tree.gene_names
    n = len(names)
    if not 1 <= k <= n:
        raise ValueError(f"k must be in [1, {n}]")
    members = {i: [i] for i in range(n)}
    if n > 1 and k < n:
        distances = gene_distances(tree)
        if sqrt:
            distances = np.sqrt(distances)
        merges = linkage(squareform(distances, checks=False), method=method)
        for step, (left, right, _, _) in enumerate(merges[: n - k]):
            members[n + step] = members.pop(int(left)) + members.pop(int(right))
    groups = [[names[index] for index in group] for group in members.values()]
    return _as_labels(groups)


def ward_sqrt(newick, k):
    """B2. Ward linkage on sqrt(path distance)."""
    return _first_merges(newick, k, "ward", sqrt=True)


def upgma(newick, k):
    """B4. UPGMA (average linkage) on path distance."""
    return _first_merges(newick, k, "average", sqrt=False)


@lru_cache(maxsize=1)
def _treecluster_module():
    scripts_dir = Path(sysconfig.get_path("scripts"))
    path = scripts_dir.joinpath("TreeCluster.py")
    if not path.exists():
        raise ImportError(f"TreeCluster.py not found at {path}; pip install treecluster")
    spec = importlib.util.spec_from_file_location("TreeCluster", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _treecluster_run(newick, threshold):
    from treeswift import read_tree_newick

    tc = _treecluster_module()
    # TreeCluster mutates the tree, so it is re-read for every threshold. Calling the
    # function directly keeps singletons as separate clusters (its CLI labels them all -1).
    clusters = tc.min_clusters_threshold_max(read_tree_newick(newick), threshold, float("-inf"))
    return [[str(x) for x in c] for c in clusters]


def treecluster_max(newick, k):
    """B3. Smallest candidate threshold giving <= k clusters; fails unless exactly k."""
    tree = parse_newick(newick)
    distances = gene_distances(tree)
    pair_indices = np.triu_indices(len(distances), 1)
    thresholds = np.unique(np.concatenate([[0.0], distances[pair_indices]]))
    thresholds = thresholds * (1 + 1e-12)  # allow relative rounding error at positive distances
    low, high = 0, len(thresholds) - 1
    cache = {}

    def run(index):
        if index not in cache:
            cache[index] = _treecluster_run(newick, float(thresholds[index]))
        return cache[index]

    while low < high:  # larger thresholds can only reduce the number of clusters
        mid = (low + high) // 2
        if len(run(mid)) <= k:
            high = mid
        else:
            low = mid + 1
    clusters = run(low)
    if len(clusters) != k:
        raise KUnattainable(f"{len(clusters)} clusters at the smallest threshold giving <= {k}")
    return _as_labels(clusters)
