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
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from treecut.tree_io import Tree, adjacency, genes_below, rooted

INF = math.inf
OBJECTIVES = ("q", "pd")


class NoLegalPartition(ValueError):
    """No k-cluster edge-cut partition satisfies the minimum cluster size."""


@dataclass(frozen=True)
class Partition:
    labels: dict[str, int]  # gene name -> cluster id 1..k (ordered by smallest gene name)
    cut_edges: tuple[int, ...]  # edge id = Newick child node id
    cost: float
    degenerate: bool  # True if all gene-gene distances are zero (every partition ties)


def _phi_table(objective: str, n_genes: int) -> np.ndarray:
    a = np.arange(n_genes + 1, dtype=float)[:, None]
    n = np.arange(n_genes + 1, dtype=float)[None, :]
    valid = (n >= 1) & (a <= n)
    phi = np.zeros((n_genes + 1, n_genes + 1))
    if objective == "q":
        np.divide(a * (n - a), n, out=phi, where=valid)
    elif objective == "pd":
        phi[valid & (a > 0) & (a < n)] = 1.0
    else:
        raise ValueError(f"unknown objective {objective!r}; use one of {OBJECTIVES}")
    return phi


def _merge(t: np.ndarray, c: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Min-plus knapsack of parent table t and child options c over (j, a)."""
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


def has_positive_distance(tree: Tree) -> bool:
    """True if some pair of genes is at positive path distance."""
    n = len(tree.genes)
    below = genes_below(tree)
    return any(tree.length[v] > 0 and 0 < len(below[v]) < n for v in range(1, len(tree.parent)))


def solve(tree: Tree, k: int, objective: str = "q", min_size: int = 2,
          root: int | None = None) -> Partition:
    """Globally optimal k-cluster edge-cut partition for the given objective."""
    n_genes = len(tree.genes)
    if not (isinstance(k, int) and 1 <= k <= n_genes):
        raise ValueError(f"k must be an integer in [1, {n_genes}], got {k!r}")
    if not (isinstance(min_size, int) and min_size >= 1):
        raise ValueError("min_size must be a positive integer")
    if objective not in OBJECTIVES:
        raise ValueError(f"unknown objective {objective!r}; use one of {OBJECTIVES}")
    if k * min_size > n_genes:
        raise NoLegalPartition(f"no edge-cut partition into {k} clusters of size >= {min_size}")
    phi = _phi_table(objective, n_genes)
    psi = np.zeros(n_genes + 1)
    psi[:min_size] = INF  # forbidden cluster sizes (and size 0)
    invalid = np.arange(n_genes + 1)[None, :] < np.arange(n_genes + 1)[:, None]
    invalid[:, 0] = True  # entries with n < a or n == 0 can never close

    root = 0 if root is None else root
    children, post = rooted(adjacency(tree), root)
    tables: dict[int, np.ndarray] = {}
    close_arg: dict[int, np.ndarray] = {}
    steps: dict[int, list] = {}
    for v in post:
        g = int(tree.is_gene[v])
        t = np.full((k, g + 1, n_genes + 1), INF)
        t[0, g, 1:] = 0.0
        steps[v] = []
        for ch, w, eid in children[v]:
            tc = tables.pop(ch)
            lc = tc.shape[1] - 1
            c = tc + w * phi[None, : lc + 1, :]  # edge kept: cost w * phi(a, n)
            idx = np.arange(1, lc + 1)
            closing = tc[:, idx, idx] + psi[idx]  # edge cut: child's cluster closes at a == n
            h = closing.min(axis=1) if lc else np.full(k, INF)
            close_arg[ch] = closing.argmin(axis=1) + 1 if lc else np.zeros(k, int)
            cut = np.zeros((k, n_genes + 1), bool)
            for j2 in range(k - 1):
                if np.isfinite(h[j2]):
                    better = h[j2] < c[j2 + 1, 0]
                    better[0] = False
                    c[j2 + 1, 0, better] = h[j2]
                    cut[j2 + 1] = better
            t, pj, pa = _merge(t, c, k)
            t[:, invalid[: t.shape[1]]] = INF
            steps[v].append((ch, eid, pj, pa, cut))
        tables[v] = t

    idx = np.arange(1, n_genes + 1)
    final = tables[root][k - 1, idx, idx] + psi[idx]
    a_root = int(final.argmin()) + 1
    cost = float(final[a_root - 1])
    if not math.isfinite(cost):
        raise NoLegalPartition(f"no edge-cut partition into {k} clusters of size >= {min_size}")

    comp_of: dict[int, int] = {}
    cut_edges: list[int] = []
    stack = [(root, k - 1, a_root, a_root, 0)]
    n_comp = 1
    while stack:
        v, j, a, n, comp = stack.pop()
        for ch, eid, pj, pa, cut in reversed(steps[v]):
            j2, a2 = int(pj[j, a, n]), int(pa[j, a, n])
            if a2 == 0 and cut[j2, n]:
                jc = j2 - 1
                ac = int(close_arg[ch][jc])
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

    first: dict[int, str] = {}
    for v, comp in comp_of.items():
        if comp not in first or tree.names[v] < first[comp]:
            first[comp] = tree.names[v]
    rank = {comp: i + 1 for i, comp in enumerate(sorted(first, key=first.get))}
    labels = {tree.names[v]: rank[comp] for v, comp in comp_of.items()}
    return Partition(labels, tuple(sorted(cut_edges)), cost, not has_positive_distance(tree))
