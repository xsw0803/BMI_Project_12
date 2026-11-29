"""External evaluation: only this module (and the benchmark driver) reads truth files."""
from __future__ import annotations

import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
from sklearn.metrics import adjusted_rand_score

from treecut.diagnostics import is_reachable, partition_cost
from treecut.tree_io import Tree

COST_TOL = 1e-9


def read_truth(path: str | Path) -> dict[str, str]:
    """truth.tsv with columns gene_id, family_id; IDs matched as exact strings."""
    truth: dict[str, str] = {}
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not {"gene_id", "family_id"} <= set(reader.fieldnames or []):
            raise ValueError(f"{path}: needs columns gene_id, family_id")
        for row in reader:
            gene, fam = row["gene_id"], row["family_id"]
            if not gene or not fam:
                raise ValueError(f"{path}: empty gene_id or family_id")
            if gene in truth:
                raise ValueError(f"{path}: duplicate gene_id {gene}")
            truth[gene] = fam
    return truth


def check_same_genes(pred: dict, truth: dict, what: str = "prediction") -> None:
    missing, extra = set(truth) - set(pred), set(pred) - set(truth)
    if missing or extra:
        raise ValueError(f"{what} and truth differ: missing {sorted(missing)[:5]}, "
                         f"extra {sorted(extra)[:5]}")


def groups_of(labels: dict[str, object]) -> list[set[str]]:
    groups: dict[object, set[str]] = {}
    for gene, lab in labels.items():
        groups.setdefault(lab, set()).add(gene)
    return list(groups.values())


def _pairs(counts) -> int:
    return int(sum(c * (c - 1) // 2 for c in counts))


def label_metrics(pred: dict[str, object], truth: dict[str, object]) -> dict[str, float]:
    """ARI, pairwise precision (false merges) and recall (false splits) by gene_id."""
    check_same_genes(pred, truth)
    genes = sorted(truth)
    p = [str(pred[g]) for g in genes]
    t = [str(truth[g]) for g in genes]
    tp = _pairs(Counter(zip(p, t)).values())
    pred_pairs, true_pairs = _pairs(Counter(p).values()), _pairs(Counter(t).values())
    sizes = Counter(p).values()
    return {
        "ari": float(adjusted_rand_score(t, p)),
        "pair_precision": tp / pred_pairs if pred_pairs else math.nan,
        "pair_recall": tp / true_pairs if true_pairs else math.nan,
        "k_observed": len(sizes),
        "n_singletons": sum(1 for s in sizes if s == 1),
    }


def overlap_index(d: np.ndarray, gene_names: list[str], truth: dict[str, str]) -> float:
    """O = P(d_within > d_between), ties counted 1/2. 0 = perfectly separated."""
    fam = np.array([truth[g] for g in gene_names])
    iu = np.triu_indices(len(gene_names), 1)
    same = fam[iu[0]] == fam[iu[1]]
    within, between = d[iu][same], np.sort(d[iu][~same])
    if len(within) == 0 or len(between) == 0:
        return math.nan
    less = np.searchsorted(between, within, side="left")
    leq = np.searchsorted(between, within, side="right")
    return float((less + 0.5 * (leq - less)).sum() / (len(within) * len(between)))


def dp_error_class(tree: Tree, pred: dict[str, int], truth: dict[str, str], objective: str,
                   min_size: int, d: np.ndarray) -> dict[str, object]:
    """Attribute an exact-DP result: correct / unreachable / objective_mismatch / tie."""
    pred_groups, true_groups = groups_of(pred), groups_of(truth)
    reachable = is_reachable(tree, true_groups, min_size)
    cost_pred = partition_cost(tree, pred_groups, objective, d)
    cost_truth = partition_cost(tree, true_groups, objective, d)
    same = {frozenset(g) for g in pred_groups} == {frozenset(g) for g in true_groups}
    tol = COST_TOL * max(abs(cost_truth), abs(cost_pred))
    if same:
        cls = "correct"
    elif not reachable:
        cls = "unreachable"
    elif cost_truth > cost_pred + tol:
        cls = "objective_mismatch"
    elif cost_truth >= cost_pred - tol:
        cls = "tie"
    else:  # the truth is legal and cheaper: impossible for an exact optimiser
        cls = "search_suboptimal"
    return {"truth_reachable": reachable, "cost_pred": cost_pred,
            "cost_truth": cost_truth, "error_class": cls}
