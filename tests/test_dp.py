"""Test the dynamic programming solver against exhaustive cuts.

Pseudocode
    Generate small trees and list their possible partitions
    Compare the solver's cost with the cheapest legal partition
    Check root changes, branch lengths and invalid inputs
"""

import random

import pytest
from treegen import all_partitions, as_partition, random_newick

from src.tree_clustering.diagnostics import is_reachable, partition_cost
from src.tree_clustering.dp import NoLegalPartition, solve
from src.dataset_io.tree_io import Tree, parse_newick


def test_four_leaf_tree_recovers_two_families():
    tree = parse_newick("((g01:1,g02:1):4,(g03:1,g04:1):4);")
    part = solve(tree, 2)
    assert part.labels == {"g01": 1, "g02": 1, "g03": 2, "g04": 2}
    assert part.cost == pytest.approx(2.0)
    assert len(part.cut_edges) == 1


def test_long_branch_example_needs_min_size_two():
    tree = parse_newick("((a:100,b:1):1,(c:1,d:1):1);")
    single = as_partition(solve(tree, 2, "q", min_size=1).labels)
    assert single == {frozenset("a"), frozenset("bcd")}
    part = solve(tree, 2, "q", min_size=2)
    assert as_partition(part.labels) == {frozenset("ab"), frozenset("cd")}
    assert part.cost == pytest.approx(51.5)


@pytest.mark.parametrize("seed", range(40))
def test_dp_matches_brute_force(seed):
    rng = random.Random(seed)
    tree = parse_newick(random_newick(rng, rng.randint(2, 7)))
    for k in range(1, min(len(tree.genes), 4) + 1):
        parts = all_partitions(tree, k)
        for objective in ("q", "pd"):
            for m in (1, 2):
                legal = [part for part in parts if all(len(group) >= m for group in part)]
                if not legal:
                    with pytest.raises(NoLegalPartition):
                        solve(tree, k, objective, m)
                    continue
                best = min(partition_cost(tree, p, objective) for p in legal)
                part = solve(tree, k, objective, m)
                got = as_partition(part.labels)
                assert part.cost == pytest.approx(best, abs=1e-9)
                assert got in parts and len(got) == k and len(part.cut_edges) == k - 1
                assert all(len(group) >= m for group in got)
                assert partition_cost(tree, got, objective) == pytest.approx(part.cost, abs=1e-9)
                assert is_reachable(tree, got, m)


@pytest.mark.parametrize("seed", range(10))
def test_optimum_does_not_depend_on_root(seed):
    rng = random.Random(100 + seed)
    tree = parse_newick(random_newick(rng, rng.randint(3, 9)))
    k = rng.randint(1, min(3, len(tree.genes)))
    ref = solve(tree, k, "q", 1).cost
    for r in range(len(tree.parent)):
        assert solve(tree, k, "q", 1, root=r).cost == pytest.approx(ref, abs=1e-9)


def test_scaling_branch_lengths_keeps_partition():
    rng = random.Random(7)
    for _ in range(10):
        tree = parse_newick(random_newick(rng, 15, p_zero=0, digits=9))
        lengths = tuple(3.7 * length for length in tree.length)
        scaled = Tree(tree.names, tree.parent, lengths, tree.is_gene, tree.genes)
        for objective in ("q", "pd"):
            a, b = solve(tree, 4, objective, 1), solve(scaled, 4, objective, 1)
            assert a.labels == b.labels and b.cost == pytest.approx(3.7 * a.cost)


def test_invalid_k_and_infeasible_min_size():
    tree = parse_newick("(a:1,b:1,c:1,d:1);")  # star: any cut isolates one gene
    with pytest.raises(ValueError):
        solve(tree, 0)
    with pytest.raises(ValueError):
        solve(tree, 5)
    with pytest.raises(NoLegalPartition):
        solve(tree, 2, "q", min_size=2)
    assert len(set(solve(tree, 4, "q", min_size=1).labels.values())) == 4


def test_zero_distance_tree_is_flagged():
    part = solve(parse_newick("((a:0,b:0):0,(c:0,d:0):0);"), 2)
    assert part.degenerate and part.cost == 0.0
    assert not solve(parse_newick("((a:1,b:1):1,(c:1,d:1):1);"), 2).degenerate
