"""Exact k-cluster edge-cut partition of a gene tree by dynamic programming.

Candidate space: delete k-1 edges; each of the k components must hold at least
`min_size` genes (and at least one). The minimised objective is a sum over clusters C:
    cost(C) = sum over edges e of C's component: w_e * phi(a_e, n_C)
where a_e is the number of C's genes on one side of e and n_C = |C|.
    "q":  phi = a(n-a)/n  ->  cost(C) = sum_{i<j in C} d(i,j) / n_C   (main method)
    "pd": phi = [0<a<n]   ->  cost(C) = total branch length spanning C

DP state at vertex v of an arbitrary rooting: (j, a, n) = clusters closed inside
subtree(v); genes of v's still-open cluster inside subtree(v); the declared final size of
that open cluster. Declaring n makes every edge cost local, so the optimum is exact and
does not depend on the chosen root. On a tree with O(N) vertices, time is
O(k^2 N^3) and traceback memory is O(k N^3) worst case.

Pseudocode
    Root the tree and visit the children before their parents
    For each branch, compare the cost of keeping it with the cost of cutting it
    Combine the child states and save the choices that give the lowest cost
    At the root, pick the lowest cost that gives exactly k clusters
    Follow the saved choices to recover the cuts and label the genes
"""
import math

import numpy as np

from src.input.gene_tree import adjacency, genes_below, rooted

INF = math.inf
OBJECTIVES = ("q", "pd")


class NoLegalPartition(ValueError):
    """No k-cluster edge-cut partition satisfies the minimum cluster size."""


class Partition:
    def __init__(self, labels, cut_edges, cost, degenerate):
        self.labels = labels  # gene name to cluster ID
        self.cut_edges = cut_edges  # edge IDs are Newick child node IDs
        self.cost = cost
        self.degenerate = degenerate  # all gene-gene distances are zero


def _phi_table(objective, n_genes):
    a = np.arange(n_genes + 1, dtype=float)[:, None]
    n = np.arange(n_genes + 1, dtype=float)[None, :]
    valid = (n >= 1) & (a <= n)
    phi = np.zeros((n_genes + 1, n_genes + 1))
    if objective == "q":
        np.divide(a * (n - a), n, out=phi, where=valid)
    elif objective == "pd":
        phi[valid & (a > 0) & (a < n)] = 1.0
    else:
        raise ValueError(f"unknown objective {objective}; use one of {OBJECTIVES}")
    return phi


def _merge(t, c, k):
    """Find the cheapest way to combine a parent table with its child options."""
    lp, lc = t.shape[1] - 1, c.shape[1] - 1
    shape = (k, lp + lc + 1, t.shape[2])
    new = np.full(shape, INF)
    pick_j = np.zeros(shape, np.int16)
    pick_a = np.zeros(shape, np.int16)
    a2_grid = np.broadcast_to(np.arange(lc + 1)[:, None], c.shape[1:])
    for j1 in range(k):
        if not np.isfinite(t[j1]).any():
            continue
        for j2 in range(k - j1):
            if not np.isfinite(c[j2]).any():
                continue
            out, pj, pa = new[j1 + j2], pick_j[j1 + j2], pick_a[j1 + j2]
            if lc <= lp:  # loop over the smaller side
                for a2 in range(lc + 1):
                    cand = t[j1] + c[j2, a2]
                    sl = slice(a2, a2 + lp + 1)
                    better = cand < out[sl]
                    if better.any():
                        out[sl][better] = cand[better]
                        pj[sl][better] = j2
                        pa[sl][better] = a2
            else:
                for a1 in range(lp + 1):
                    cand = t[j1, a1] + c[j2]
                    sl = slice(a1, a1 + lc + 1)
                    better = cand < out[sl]
                    if better.any():
                        out[sl][better] = cand[better]
                        pj[sl][better] = j2
                        pa[sl][better] = a2_grid[better]
    return new, pick_j, pick_a


def has_positive_distance(tree):
    """True if some pair of genes is at positive path distance."""
    n = len(tree.genes)
    below = genes_below(tree)
    for node in range(1, len(tree.parent)):
        if tree.length[node] > 0 and 0 < len(below[node]) < n:
            return True
    return False


def solve(tree, k, objective="q", min_size=2, root=None):
    """Globally optimal k-cluster edge-cut partition for the given objective."""
    n_genes = len(tree.genes)
    if not (isinstance(k, int) and 1 <= k <= n_genes):
        raise ValueError(f"k must be an integer in [1, {n_genes}], got {k}")
    if not (isinstance(min_size, int) and min_size >= 1):
        raise ValueError("min_size must be a positive integer")
    if objective not in OBJECTIVES:
        raise ValueError(f"unknown objective {objective}; use one of {OBJECTIVES}")
    if k * min_size > n_genes:
        raise NoLegalPartition(f"no edge-cut partition into {k} clusters of size >= {min_size}")
    edge_cost = _phi_table(objective, n_genes)
    size_penalty = np.zeros(n_genes + 1)
    size_penalty[:min_size] = INF
    invalid = np.arange(n_genes + 1)[None, :] < np.arange(n_genes + 1)[:, None]
    invalid[:, 0] = True  # entries with n < a or n == 0 can never close

    if root is None:
        root = 0
    children, postorder = rooted(adjacency(tree), root)
    tables = {}
    closed_size = {}
    steps = {}
    for node in postorder:
        gene_count = int(tree.is_gene[node])
        table = np.full((k, gene_count + 1, n_genes + 1), INF)
        table[0, gene_count, 1:] = 0.0
        steps[node] = []
        for child, length, edge in children[node]:
            child_table = tables.pop(child)
            child_gene_count = child_table.shape[1] - 1
            options = child_table + length * edge_cost[None, : child_gene_count + 1, :]

            # Cutting a branch closes the child's open cluster at its final size.
            sizes = np.arange(1, child_gene_count + 1)
            closing = child_table[:, sizes, sizes] + size_penalty[sizes]
            if child_gene_count:
                cut_cost = closing.min(axis=1)
                closed_size[child] = closing.argmin(axis=1) + 1
            else:
                cut_cost = np.full(k, INF)
                closed_size[child] = np.zeros(k, int)
            cut = np.zeros((k, n_genes + 1), bool)
            for j2 in range(k - 1):
                if np.isfinite(cut_cost[j2]):
                    better = cut_cost[j2] < options[j2 + 1, 0]
                    better[0] = False
                    options[j2 + 1, 0, better] = cut_cost[j2]
                    cut[j2 + 1] = better
            table, pick_j, pick_a = _merge(table, options, k)
            table[:, invalid[: table.shape[1]]] = INF
            steps[node].append((child, edge, pick_j, pick_a, cut))
        tables[node] = table

    # The open cluster at the root is the last of the k clusters.
    sizes = np.arange(1, n_genes + 1)
    final = tables[root][k - 1, sizes, sizes] + size_penalty[sizes]
    a_root = int(final.argmin()) + 1
    cost = float(final[a_root - 1])
    if not math.isfinite(cost):
        raise NoLegalPartition(f"no edge-cut partition into {k} clusters of size >= {min_size}")

    # Work back from the chosen root state to recover the cuts.
    comp_of = {}
    cut_edges = []
    stack = [(root, k - 1, a_root, a_root, 0)]
    n_comp = 1
    while stack:
        v, j, a, n, comp = stack.pop()
        node_steps = steps[v]
        for step_index in range(len(node_steps) - 1, -1, -1):
            ch, eid, pj, pa, cut = node_steps[step_index]
            j2, a2 = int(pj[j, a, n]), int(pa[j, a, n])
            if a2 == 0 and cut[j2, n]:
                jc = j2 - 1
                ac = int(closed_size[ch][jc])
                cut_edges.append(eid)
                stack.append((ch, jc, ac, ac, n_comp))
                n_comp += 1
            else:
                stack.append((ch, j2, a2, n, comp))
            j, a = j - j2, a - a2
        if (j, a) != (0, int(tree.is_gene[v])):
            raise RuntimeError("DP traceback inconsistency")
        if tree.is_gene[v]:
            comp_of[v] = comp

    first = {}
    for v, comp in comp_of.items():
        if comp not in first or tree.names[v] < first[comp]:
            first[comp] = tree.names[v]
    rank = {}
    components = sorted(first, key=first.get)
    for cluster_id, comp in enumerate(components, 1):
        rank[comp] = cluster_id
    labels = {}
    for node, comp in comp_of.items():
        labels[tree.names[node]] = rank[comp]
    return Partition(labels, tuple(sorted(cut_edges)), cost, not has_positive_distance(tree))
