"""Comparison methods. Each takes only the tree (and k) and returns gene -> cluster id.

B1 longest_edges   cut the k-1 longest edges of the unrooted tree that keep every
                   part gene-bearing (the "k-1 longest branches" baseline of the brief)
B2 ward_sqrt       Ward linkage on sqrt(path distance). Tree path distances are squared
                   Euclidean, so this greedily minimises the same objective as q-DP
                   (sum of q), without edge-cut or minimum-size constraints
B3 treecluster_max TreeCluster 1.0.5 "max" mode (Balaban et al. 2019); the threshold is
                   bisected over the pairwise distances to obtain exactly k clusters
B4 upgma           UPGMA (average linkage) on path distance, the distance clustering named
                   in the proposal; no topology constraint
"""
from __future__ import annotations

import importlib.util
import sysconfig
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from treecut.tree_io import Tree, gene_distances, parse_newick, unrooted_newick


class KUnattainable(RuntimeError):
    """The method cannot produce exactly k clusters on this tree."""


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.root = list(range(n))

    def find(self, x: int) -> int:
        while self.root[x] != x:
            self.root[x] = self.root[self.root[x]]
            x = self.root[x]
        return x

    def union(self, a: int, b: int) -> None:
        self.root[self.find(a)] = self.find(b)


def _groups_after_cuts(tree: Tree, cuts: set[int]) -> dict[int, list[str]]:
    uf = _UnionFind(len(tree.parent))
    for v in range(1, len(tree.parent)):
        if v not in cuts:
            uf.union(v, tree.parent[v])
    groups: dict[int, list[str]] = {}
    for g in tree.genes:
        groups.setdefault(uf.find(g), []).append(tree.names[g])
    return groups


def _as_labels(groups: list[list[str]]) -> dict[str, int]:
    ordered = sorted(groups, key=min)
    return {g: i + 1 for i, grp in enumerate(ordered) for g in grp}


def longest_edges(newick: str, k: int) -> dict[str, int]:
    """B1. Degree-2 vertices are suppressed first, so rooting cannot split an edge."""
    tree = parse_newick(unrooted_newick(parse_newick(newick))[0])
    order = sorted(range(1, len(tree.parent)), key=lambda e: (-tree.length[e], e))
    cuts: set[int] = set()
    for e in order:
        if len(cuts) == k - 1:
            break
        if len(_groups_after_cuts(tree, cuts | {e})) == len(cuts) + 2:
            cuts.add(e)
    groups = list(_groups_after_cuts(tree, cuts).values())
    if len(groups) != k:
        raise KUnattainable(f"only {len(groups)} legal parts")
    return _as_labels(groups)


def _first_merges(newick: str, k: int, method: str, sqrt: bool) -> dict[str, int]:
    """Apply the first N-k merges of a scipy linkage, which always leaves exactly k clusters."""
    tree = parse_newick(newick)
    names = tree.gene_names
    n = len(names)
    if not 1 <= k <= n:
        raise ValueError(f"k must be in [1, {n}]")
    members = {i: [i] for i in range(n)}
    if n > 1 and k < n:
        d = gene_distances(tree)
        z = linkage(squareform(np.sqrt(d) if sqrt else d, checks=False), method=method)
        for step, (a, b, _, _) in enumerate(z[: n - k]):
            members[n + step] = members.pop(int(a)) + members.pop(int(b))
    return _as_labels([[names[i] for i in m] for m in members.values()])


def ward_sqrt(newick: str, k: int) -> dict[str, int]:
    """B2. Ward linkage on sqrt(path distance)."""
    return _first_merges(newick, k, "ward", sqrt=True)


def upgma(newick: str, k: int) -> dict[str, int]:
    """B4. UPGMA (average linkage) on path distance, as in the proposal."""
    return _first_merges(newick, k, "average", sqrt=False)


@lru_cache(maxsize=1)
def _treecluster_module():
    path = Path(sysconfig.get_path("scripts")) / "TreeCluster.py"
    if not path.exists():
        raise ImportError(f"TreeCluster.py not found at {path}; pip install treecluster")
    spec = importlib.util.spec_from_file_location("TreeCluster", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _treecluster_run(newick: str, threshold: float) -> list[list[str]]:
    from treeswift import read_tree_newick

    tc = _treecluster_module()
    # TreeCluster mutates the tree, so it is re-read for every threshold. Calling the
    # function directly keeps singletons as separate clusters (its CLI labels them all -1).
    clusters = tc.min_clusters_threshold_max(read_tree_newick(newick), threshold, float("-inf"))
    return [[str(x) for x in c] for c in clusters]


def treecluster_max(newick: str, k: int) -> dict[str, int]:
    """B3. Smallest candidate threshold giving <= k clusters; fails unless exactly k."""
    tree = parse_newick(newick)
    d = gene_distances(tree)
    cand = np.unique(np.concatenate([[0.0], d[np.triu_indices(len(d), 1)]]))
    cand = cand * (1 + 1e-12)  # allow relative rounding error at positive distances
    lo, hi = 0, len(cand) - 1
    cache: dict[int, list[list[str]]] = {}

    def run(i: int) -> list[list[str]]:
        if i not in cache:
            cache[i] = _treecluster_run(newick, float(cand[i]))
        return cache[i]

    while lo < hi:  # number of clusters is non-increasing in the threshold
        mid = (lo + hi) // 2
        if len(run(mid)) <= k:
            hi = mid
        else:
            lo = mid + 1
    clusters = run(lo)
    if len(clusters) != k:
        raise KUnattainable(f"{len(clusters)} clusters at the smallest threshold giving <= {k}")
    return _as_labels(clusters)
