"""Score predictions against reference labels and diagnose exact DP results.

Pseudocode
    Match each predicted label to its reference label by gene ID
    Count gene pairs grouped together and calculate the agreement scores
    Compare distances within families with distances between families
    For DP, check whether the reference groups can be cut from the tree
    Compare the cost of the reference and predicted groups
"""
import math
from collections import Counter

import numpy as np
from sklearn.metrics import adjusted_rand_score

from src.tree_clustering.diagnostics import is_reachable, partition_cost
from src.dataset_io.case_manifest import check_same_genes

COST_TOL = 1e-9


def groups_of(labels):
    groups = {}
    for gene, label in labels.items():
        if label not in groups:
            groups[label] = set()
        groups[label].add(gene)
    return list(groups.values())


def _pairs(counts):
    return int(sum(c * (c - 1) // 2 for c in counts))


def label_metrics(pred, truth):
    """ARI, pairwise precision and recall, and exact recovery by gene_id."""
    check_same_genes(pred, truth)
    genes = sorted(truth)
    predicted = [str(pred[gene]) for gene in genes]
    reference = [str(truth[gene]) for gene in genes]
    predicted_sizes = Counter(predicted).values()
    # A pair agrees when both genes have the same predicted and reference labels.
    shared_pairs = _pairs(Counter(zip(predicted, reference)).values())
    predicted_pairs = _pairs(predicted_sizes)
    reference_pairs = _pairs(Counter(reference).values())
    return {
        "ari": float(adjusted_rand_score(reference, predicted)),
        "pair_precision": shared_pairs / predicted_pairs if predicted_pairs else math.nan,
        "pair_recall": shared_pairs / reference_pairs if reference_pairs else math.nan,
        "exact_recovery": shared_pairs == predicted_pairs == reference_pairs,
        "k_observed": len(predicted_sizes),
        "n_singletons": sum(1 for size in predicted_sizes if size == 1),
    }


def overlap_index(d, gene_names, truth):
    """O = P(d_within > d_between), ties counted 1/2. 0 = perfectly separated."""
    families = np.array([truth[gene] for gene in gene_names])
    first, second = np.triu_indices(len(gene_names), 1)
    same_family = families[first] == families[second]
    pair_distances = d[first, second]
    within = pair_distances[same_family]
    between = np.sort(pair_distances[~same_family])
    if len(within) == 0 or len(between) == 0:
        return math.nan
    smaller = np.searchsorted(between, within, side="left")
    smaller_or_equal = np.searchsorted(between, within, side="right")
    ties = smaller_or_equal - smaller
    return float((smaller + 0.5 * ties).sum() / (len(within) * len(between)))


def dp_error_class(tree, pred, truth, objective, min_size, d):
    """Attribute an exact-DP result: correct / unreachable / objective_mismatch / tie."""
    pred_groups, true_groups = groups_of(pred), groups_of(truth)
    reachable = is_reachable(tree, true_groups, min_size)
    cost_pred = partition_cost(tree, pred_groups, objective, d)
    cost_truth = partition_cost(tree, true_groups, objective, d)
    same = {frozenset(g) for g in pred_groups} == {frozenset(g) for g in true_groups}
    tol = COST_TOL * max(abs(cost_truth), abs(cost_pred))
    if same:
        error_class = "correct"
    elif not reachable:
        error_class = "unreachable"
    elif cost_truth > cost_pred + tol:
        error_class = "objective_mismatch"
    elif cost_truth >= cost_pred - tol:
        error_class = "tie"
    else:  # the truth is legal and cheaper: impossible for an exact optimiser
        error_class = "search_suboptimal"
    return {"truth_reachable": reachable, "cost_pred": cost_pred,
            "cost_truth": cost_truth, "error_class": error_class}
