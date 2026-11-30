"""Generate small trees and enumerate partitions for the tests.

Pseudocode
    Split gene names into random branches and assign branch lengths
    Try every combination of k minus one cuts
    Save the gene groups when the cuts give exactly k non-empty clusters
"""
from itertools import combinations


def random_newick(rng, n_leaves, p_multi=0.25, p_zero=0.15, p_unary=0.1, digits=4):
    def blen():
        if rng.random() < p_zero:
            return "0"
        return str(round(rng.expovariate(1.0), digits))

    def build(leaves):
        if len(leaves) == 1:
            s = leaves[0]
        else:
            parts = 2
            if len(leaves) >= 3 and rng.random() < p_multi:
                parts = 3
            leaves = leaves[:]
            rng.shuffle(leaves)
            cuts = sorted(rng.sample(range(1, len(leaves)), parts - 1))
            bounds = [0] + cuts + [len(leaves)]
            branches = []
            for start, stop in zip(bounds, bounds[1:]):
                branch = build(leaves[start:stop])
                branches.append(f"{branch}:{blen()}")
            s = "(" + ",".join(branches) + ")"
        if rng.random() < p_unary:
            s = f"({s}:{blen()})"
        return s

    leaves = []
    for index in range(n_leaves):
        leaves.append(f"g{index:03d}")
    return build(leaves) + ";"


def all_partitions(tree, k):
    """Every gene partition reachable by deleting k-1 edges (each part gene-bearing)."""
    edges = range(1, len(tree.parent))
    found = set()
    for cut in combinations(edges, k - 1):
        root = list(range(len(tree.parent)))

        def find(x):
            while root[x] != x:
                root[x] = root[root[x]]
                x = root[x]
            return x

        cut = set(cut)
        for v in edges:
            if v not in cut:
                root[find(v)] = find(tree.parent[v])
        labels = {}
        for gene in tree.genes:
            labels[tree.names[gene]] = find(gene)
        partition = as_partition(labels)
        if len(partition) == k:
            found.add(partition)
    return found


def as_partition(labels):
    # Sort the genes and groups so equivalent partitions compare equal.
    groups = {}
    for gene, cluster in labels.items():
        if cluster not in groups:
            groups[cluster] = []
        groups[cluster].append(gene)
    clusters = []
    for group in groups.values():
        clusters.append(tuple(sorted(group)))
    clusters.sort()
    return tuple(clusters)
