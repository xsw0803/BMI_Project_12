"""Check Newick parsing, root changes and path distances.

Pseudocode
    Parse fixed Newick examples
    Rewrite trees from different roots
    Check that the leaves and their path distances agree
"""

import random

import numpy as np
import pytest
from treegen import random_newick

from src.input.gene_tree import gene_distances, genes_below, parse_newick, unrooted_newick


def test_root_stem_and_internal_labels_are_ignored():
    tree = parse_newick("((a:1,b:1)95:1,c:1)root:5;")
    assert tree.gene_names == ["a", "b", "c"]
    assert gene_distances(tree)[0, 2] == 3.0


def _named_distances(newick):
    tree = parse_newick(newick)
    d = gene_distances(tree)
    names = tree.gene_names
    distances = {}
    for i, first in enumerate(names):
        for j, second in enumerate(names):
            distances[(first, second)] = d[i, j]
    return distances


def test_unrooted_rewrite_hides_degree2_root_and_keeps_distances():
    text = "((a:1,b:2):3,((c:1,d:1):0.5,e:2):4);"
    ref = _named_distances(text)
    nwk, n_internal = unrooted_newick(parse_newick(text))
    tree = parse_newick(nwk)
    assert n_internal == 3  # 4 internal vertices minus the suppressed degree-2 root
    assert len(tree.parent) == 2 * len(tree.genes) - 2  # unrooted binary: N genes, N-2 internal
    for r in range(n_internal):
        assert _named_distances(unrooted_newick(parse_newick(text), r)[0]) == pytest.approx(ref)


def _root_split(newick):
    """Gene sets hanging off the root of a Newick string (independent of child order)."""
    tree = parse_newick(newick)
    below = genes_below(tree)
    branches = []
    for node in range(1, len(tree.parent)):
        if tree.parent[node] == 0:
            branches.append(sorted(below[node]))
    return sorted(branches)


def test_default_rewrite_root_is_not_next_to_the_original_root():
    # The original root joins (x,y) and ((a,b),c); the rewrite must not start next to it.
    text = "((x:1,y:1):3,((a:1,b:1):0.5,c:2):4);"
    assert _root_split(unrooted_newick(parse_newick(text))[0]) == [["a"], ["b"], ["c", "x", "y"]]


@pytest.mark.parametrize("seed", range(10))
def test_default_rewrite_root_does_not_depend_on_input_rooting(seed):
    rng = random.Random(seed)
    text = random_newick(rng, rng.randint(3, 20))
    tree = parse_newick(text)
    n_internal = unrooted_newick(tree)[1]
    inputs = [text]
    for root in range(n_internal):
        newick = unrooted_newick(tree, root)[0]
        inputs.append(newick)
    rewritten = set()
    for newick in inputs:
        standard = unrooted_newick(parse_newick(newick))[0]
        rewritten.add(standard)
    assert len(rewritten) == 1


def test_unrooted_rewrite_drops_unary_chains_and_dangling_root():
    text = "(((a:1,b:1):2):1,(c:1):1);"
    nwk, n_internal = unrooted_newick(parse_newick(text))
    assert n_internal == 1
    d = gene_distances(parse_newick(nwk))
    assert np.allclose(d, gene_distances(parse_newick(text)))


def test_single_gene_tree():
    assert unrooted_newick(parse_newick("(a:1);")) == ("a;", 0)
