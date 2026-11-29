"""Check the expected behavior of the benchmark baselines.

Pseudocode
    Run the methods on small fixed trees with known groups
    Check the number of groups on random trees
    Compare against SciPy and exercise the TreeCluster threshold limits
"""

import random

import pytest
from treegen import as_partition, random_newick

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from src.baselines.tree_baselines import (KUnattainable, longest_edges, treecluster_max, upgma,
                                 ward_sqrt)
from src.tree_clustering.dp import solve
from src.dataset_io.tree_io import gene_distances, parse_newick, unrooted_newick

CLEAR = "(((a:0.1,b:0.1):2,(c:0.1,d:0.1):2):1,((e:0.1,f:0.1):2,(g:0.1,h:0.1):2):1);"
EXPECTED = {frozenset("ab"), frozenset("cd"), frozenset("ef"), frozenset("gh")}


@pytest.mark.parametrize("method", [longest_edges, ward_sqrt, treecluster_max, upgma])
def test_clear_tree_is_recovered(method):
    assert as_partition(method(CLEAR, 4)) == EXPECTED


def test_upgma_matches_scipy_average_linkage_cut_at_k():
    rng = random.Random(11)
    for _ in range(20):
        nwk = random_newick(rng, rng.randint(4, 25), p_zero=0, digits=9)
        tree = parse_newick(nwk)
        k = rng.randint(1, len(tree.genes))
        z = linkage(squareform(gene_distances(tree), checks=False), method="average")
        ref = fcluster(z, k, criterion="maxclust")
        names = tree.gene_names
        assert as_partition(upgma(nwk, k)) == as_partition(dict(zip(names, ref)))
        assert len(np.unique(ref)) == k


@pytest.mark.parametrize("method", [longest_edges, ward_sqrt, upgma])
def test_exactly_k_groups_on_random_trees(method):
    rng = random.Random(3)
    for _ in range(20):
        nwk = random_newick(rng, rng.randint(4, 25))
        tree = parse_newick(nwk)
        k = rng.randint(1, len(tree.genes))
        labels = method(nwk, k)
        assert sorted(labels) == sorted(tree.gene_names)
        assert len(set(labels.values())) == k


def test_longest_edges_equals_pd_dp_for_two_clusters():
    rng = random.Random(5)
    for _ in range(30):
        nwk = random_newick(rng, rng.randint(3, 25), p_multi=0, p_zero=0, p_unary=0, digits=9)
        assert as_partition(longest_edges(nwk, 2)) == as_partition(
            solve(parse_newick(nwk), 2, "pd", 1).labels)


def test_longest_edges_ignores_root_position():
    rng = random.Random(9)
    for _ in range(10):
        tree = parse_newick(random_newick(rng, 12, p_zero=0, digits=9))
        nwk0, n_internal = unrooted_newick(tree, 0)
        ref = as_partition(longest_edges(nwk0, 3))
        for r in range(1, n_internal):
            assert as_partition(longest_edges(unrooted_newick(tree, r)[0], 3)) == ref


def test_treecluster_counts_singletons_and_reports_unattainable_k():
    labels = treecluster_max("((a:5,b:0.1):0.1,(c:0.1,d:0.1):0.1);", 3)
    assert len(set(labels.values())) == 3  # 'a' is its own cluster, not a shared -1 label
    with pytest.raises(KUnattainable):  # equal star: 4 clusters, then 1 cluster
        treecluster_max("(a:1,b:1,c:1,d:1);", 2)


def test_treecluster_can_separate_clusters_on_very_short_branches():
    tree = "((a:1e-16,b:1e-16):4e-16,(c:1e-16,d:1e-16):4e-16);"
    assert as_partition(treecluster_max(tree, 2)) == {frozenset("ab"), frozenset("cd")}
