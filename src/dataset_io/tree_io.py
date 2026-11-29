"""Newick parsing, validation and unrooted re-writing of gene trees.

Genes are the Newick leaves (nodes without children); their IDs must be non-empty and
unique. Every non-root edge needs a finite length >= 0; a root stem length is ignored.
Internal node labels (e.g. support values) are kept as names but never used.

Pseudocode
    Read the Newick text and record each node, parent and branch length
    Identify the leaf genes and check their IDs and branch lengths
    Walk the tree to collect genes below nodes or compute path distances
    For benchmarking, remove redundant nodes and write a common Newick form
"""
import math
from pathlib import Path

import numpy as np


class Tree:
    def __init__(self, names, parent, length, is_gene, genes):
        self.names = names
        self.parent = parent  # -1 for the root
        self.length = length  # incoming edge length, 0.0 for the root
        self.is_gene = is_gene
        self.genes = genes  # gene node IDs in Newick order

    @property
    def gene_names(self):
        return [self.names[v] for v in self.genes]


class TreeFormatError(ValueError):
    """Raised for malformed or invalid Newick input."""


def read_newick(path):
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    return parse_newick(text)


def parse_newick(text):
    """Parse one Newick tree (no comments or quoted labels)."""
    s = text.strip()
    if not s.endswith(";"):
        raise TreeFormatError("Newick string must end with ';'")
    s = s[:-1]
    if any(ch in s for ch in "[]'\";"):
        raise TreeFormatError("comments, quoted labels and multiple trees are unsupported")

    parent, label = [-1], [""]
    stack = []
    cur, i = 0, 0
    expecting_node = True
    while True:
        while i < len(s) and s[i].isspace():
            i += 1
        if i < len(s) and s[i] == "(" and expecting_node:
            stack.append(cur)
            parent.append(cur)
            label.append("")
            cur = len(parent) - 1
            i += 1
            continue

        # Read a leaf label or the suffix of a just-closed internal node.
        j = i
        while j < len(s) and s[j] not in "(),":
            j += 1
        name, sep, raw = s[i:j].strip().partition(":")
        name, raw = name.strip(), raw.strip()
        if any(ch.isspace() for ch in name) or ":" in raw:
            raise TreeFormatError("invalid unquoted label or branch length")
        if expecting_node and not name:
            raise TreeFormatError("every gene leaf needs a non-empty ID")
        label[cur] = name + sep + raw
        if j == len(s):
            if stack:
                raise TreeFormatError("unbalanced '('")
            break
        if s[j] == "," and stack:
            parent.append(stack[-1])
            label.append("")
            cur = len(parent) - 1
            expecting_node = True
        elif s[j] == ")" and stack:
            cur = stack.pop()
            expecting_node = False
        else:
            raise TreeFormatError(f"unexpected {s[j]} in Newick tree")
        i = j + 1

    names, lengths = [], []
    for v, lab in enumerate(label):
        name, sep, raw = lab.partition(":")
        names.append(name)
        if v == 0:
            lengths.append(0.0)
            continue
        if not sep or raw == "":
            raise TreeFormatError(f"missing branch length at node {v} ({name})")
        try:
            x = float(raw)
        except ValueError as exc:
            raise TreeFormatError(f"bad branch length {raw}") from exc
        if not math.isfinite(x) or x < 0:
            raise TreeFormatError(f"branch length must be finite and >= 0: {raw}")
        lengths.append(x)

    n_children = [0] * len(parent)
    for v in range(1, len(parent)):
        n_children[parent[v]] += 1
    is_gene = tuple(c == 0 for c in n_children)
    genes = tuple(v for v in range(len(parent)) if is_gene[v])
    gene_names = [names[v] for v in genes]
    if any(not g for g in gene_names):
        raise TreeFormatError("every gene leaf needs a non-empty ID")
    if len(set(gene_names)) != len(gene_names):
        raise TreeFormatError("duplicate gene IDs")
    return Tree(tuple(names), tuple(parent), tuple(lengths), is_gene, genes)


def adjacency(tree):
    """Undirected adjacency: adj[u] = [(v, length, edge_id)], edge_id = Newick child id."""
    adj = [[] for _ in tree.parent]
    for v in range(1, len(tree.parent)):
        p, w = tree.parent[v], tree.length[v]
        adj[p].append((v, w, v))
        adj[v].append((p, w, v))
    return adj


def rooted(adj, root):
    """Children lists of the tree rooted at `root`, and a post-order of vertices."""
    children = [[] for _ in adj]
    seen = [False] * len(adj)
    seen[root] = True
    pre, stack = [], [root]
    while stack:
        u = stack.pop()
        pre.append(u)
        for v, w, eid in adj[u]:
            if not seen[v]:
                seen[v] = True
                children[u].append((v, w, eid))
                stack.append(v)
    return children, pre[::-1]


def genes_below(tree):
    """Gene names below each node in the Newick rooting (children have larger ids)."""
    below = [set() for _ in tree.parent]
    for v in range(len(tree.parent) - 1, 0, -1):
        if tree.is_gene[v]:
            below[v].add(tree.names[v])
        below[tree.parent[v]] |= below[v]
    if tree.is_gene[0]:
        below[0].add(tree.names[0])
    return [frozenset(b) for b in below]


def gene_distances(tree):
    """Path-length distance matrix between genes, in `tree.genes` order."""
    adj = adjacency(tree)
    n_genes = len(tree.genes)
    distances = np.zeros((n_genes, n_genes))
    for row, gene in enumerate(tree.genes):
        distance = {gene: 0.0}
        stack = [gene]
        while stack:
            node = stack.pop()
            for neighbour, length, _ in adj[node]:
                if neighbour not in distance:
                    distance[neighbour] = distance[node] + length
                    stack.append(neighbour)
        distances[row] = [distance[other_gene] for other_gene in tree.genes]
    return distances


def _clean_adjacency(tree):
    """Drop gene-less dangling vertices and suppress non-gene degree-2 vertices."""
    adj = {v: {} for v in range(len(tree.parent))}
    for v in range(1, len(tree.parent)):
        p, w = tree.parent[v], tree.length[v]
        adj[v][p] = w
        adj[p][v] = w
    suppress = len(tree.genes) > 2  # a 2-gene tree keeps its single internal vertex
    changed = True
    while changed:
        changed = False
        for v in list(adj):
            if tree.is_gene[v] or v not in adj:
                continue
            nbrs = adj[v]
            if len(nbrs) <= 1 and len(adj) > 1:
                for u in nbrs:
                    del adj[u][v]
                del adj[v]
                changed = True
            elif len(nbrs) == 2 and suppress:
                (a, wa), (b, wb) = nbrs.items()
                del adj[a][v], adj[b][v], adj[v]
                adj[a][b] = adj[b][a] = wa + wb
                changed = True
    return adj


def unrooted_newick(tree, root_index=None):
    """Re-write the tree as an unrooted representation.

    Gene-less dangling vertices are removed and non-gene degree-2 vertices (including a
    degree-2 root) are suppressed. By default the result is written rooted at the internal
    vertex next to the gene with the smallest ID, which depends only on the unrooted tree
    and the gene IDs, so the biological root position is not exposed. With `root_index`,
    it is rooted at that internal vertex instead (taken modulo the number of internal
    vertices, ordered by original id). Returns (newick, n_internal).
    """
    adj = _clean_adjacency(tree)
    internal = sorted(v for v in adj if not tree.is_gene[v])
    if not internal:  # single-gene tree
        return f"{tree.names[next(iter(adj))]};", 0
    if root_index is None:
        first_gene = min((v for v in adj if tree.is_gene[v]), key=lambda v: tree.names[v])
        root = next(iter(adj[first_gene]))
    else:
        root = internal[root_index % len(internal)]
    parent = {root: root}
    order, stack = [root], [root]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in parent:
                parent[v] = u
                order.append(v)
                stack.append(v)
    # Order each subtree by its smallest gene ID to get a consistent Newick string.
    text = {}
    smallest_gene = {}
    for u in reversed(order):
        kids = [v for v in adj[u] if v != root and parent[v] == u]
        kids.sort(key=smallest_gene.get)
        if kids:
            smallest_gene[u] = smallest_gene[kids[0]]
            branches = [f"{text[child]}:{adj[u][child]}" for child in kids]
            text[u] = "(" + ",".join(branches) + ")"
        else:
            smallest_gene[u] = tree.names[u]
            text[u] = tree.names[u]
    return text[root] + ";", len(internal)
