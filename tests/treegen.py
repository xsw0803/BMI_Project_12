"""Generate small trees and enumerate partitions for the tests.

Pseudocode
    Split gene names into random branches and assign branch lengths
    Try every combination of k minus one cuts
    Save the gene groups when the cuts give exactly k non-empty clusters
"""
from itertools import combinations


def random_newick(rng, n_leaves, p_multi=0.25, p_zero=0.15, p_unary=0.1, digits=4):
    def blen():
        return "0" if rng.random() < p_zero else str(round(rng.expovariate(1.0), digits))

    def build(leaves):
        if len(leaves) == 1:
            s = leaves[0]
        else:
            parts = 3 if len(leaves) >= 3 and rng.random() < p_multi else 2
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

    return build([f"g{i:03d}" for i in range(n_leaves)]) + ";"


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
        groups = {}
        for gene in tree.genes:
            cluster = find(gene)
            if cluster not in groups:
                groups[cluster] = set()
            groups[cluster].add(tree.names[gene])
        if len(groups) == k:
            found.add(frozenset(frozenset(s) for s in groups.values()))
    return found


def as_partition(labels):
    groups = {}
    for gene, cluster in labels.items():
        if cluster not in groups:
            groups[cluster] = set()
        groups[cluster].add(gene)
    return frozenset(frozenset(s) for s in groups.values())
