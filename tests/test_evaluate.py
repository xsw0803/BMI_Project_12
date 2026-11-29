"""Check the evaluation scores on small examples.

Pseudocode
    Pair predicted and reference labels by gene ID
    Compare the scores with values calculated by hand
    Check missing labels, duplicate IDs and DP error descriptions
"""

import random

import numpy as np
import pytest

from src.dataset_io.case_manifest import read_truth
from src.evaluation.metrics import dp_error_class, label_metrics, overlap_index
from src.tree_clustering.dp import solve
from src.dataset_io.tree_io import gene_distances, parse_newick


def test_metrics_ignore_label_names_and_order():
    truth = {"a": "X", "b": "X", "c": "Y", "d": "Y", "e": "Z"}
    pred = {"a": 1, "b": 1, "c": 2, "d": 3, "e": 3}
    ref = label_metrics(pred, truth)
    renamed = {g: {1: "p", 2: "q", 3: "r"}[c] for g, c in pred.items()}
    items = list(renamed.items())
    random.Random(1).shuffle(items)
    assert label_metrics(dict(items), truth) == ref


def test_pairwise_precision_recall_by_hand():
    truth = {"a": "F", "b": "F", "c": "F", "d": "G"}
    pred = {"a": 1, "b": 1, "c": 2, "d": 2}
    m = label_metrics(pred, truth)
    assert m["pair_precision"] == pytest.approx(1 / 2)  # ab correct, cd a false merge
    assert m["pair_recall"] == pytest.approx(1 / 3)  # ab of ab, ac, bc
    assert m["k_observed"] == 2 and m["n_singletons"] == 0


def test_missing_or_extra_genes_raise():
    with pytest.raises(ValueError):
        label_metrics({"a": 1, "b": 1}, {"a": "F", "b": "F", "c": "G"})
    with pytest.raises(ValueError):
        label_metrics({"a": 1, "b": 1, "x": 2}, {"a": "F", "b": "F"})


def test_read_truth_rejects_duplicates(tmp_path):
    labels_path = tmp_path.joinpath("truth.tsv")
    labels_path.write_text("gene_id\tfamily_id\na\tF\na\tG\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_truth(labels_path)


def test_overlap_index():
    tree = parse_newick("((a:1,b:1):4,(c:1,d:1):4);")
    d = gene_distances(tree)
    assert overlap_index(d, tree.gene_names, {"a": "F", "b": "F", "c": "G", "d": "G"}) == 0.0
    # non-convex labelling: within pairs (a,c),(b,d)=10; between: ab=2, cd=2, ad=10, bc=10
    o = overlap_index(d, tree.gene_names, {"a": "F", "c": "F", "b": "G", "d": "G"})
    assert o == pytest.approx((2 + 0.5 * 2) * 2 / 8)
    assert np.isnan(overlap_index(d, tree.gene_names, dict.fromkeys("abcd", "F")))


def test_error_classes():
    tree = parse_newick("((a:100,b:1):1,(c:1,d:1):1);")
    d = gene_distances(tree)
    truth = {"a": "F", "b": "F", "c": "G", "d": "G"}
    good = dp_error_class(tree, solve(tree, 2, "q", 2).labels, truth, "q", 2, d)
    assert good["error_class"] == "correct"
    bad = dp_error_class(tree, solve(tree, 2, "q", 1).labels, truth, "q", 1, d)
    assert bad["error_class"] == "objective_mismatch"
    assert bad["cost_truth"] > bad["cost_pred"]
    crossed = {"a": "F", "c": "F", "b": "G", "d": "G"}
    out = dp_error_class(tree, solve(tree, 2, "q", 2).labels, crossed, "q", 2, d)
    assert out["error_class"] == "unreachable" and not out["truth_reachable"]
