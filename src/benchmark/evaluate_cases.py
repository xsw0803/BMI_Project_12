"""Run and score the registered methods on one benchmark case.

Pseudocode
    Prepare one anonymous tree and its reference labels
    Compute the information shared by all methods on this tree
    Run and time each method using the same tree and k
    Score valid predictions and record a result row for every method
"""
from time import perf_counter

from src.benchmark.method_registry import METHODS, MethodFailure, run_method
from src.dataset_io.prepare_case import prepare_case
from src.dataset_io.tree_io import gene_distances, parse_newick
from src.evaluation.metrics import dp_error_class, groups_of, label_metrics, overlap_index
from src.tree_clustering.diagnostics import is_reachable


def evaluate_case(case, method_ids):
    case_fields = {
        "case_id": case.case_id,
        "base_id": case.base_id,
        "split": case.split,
        "scenario": case.scenario,
        "tree_kind": case.tree_kind,
        "k_target": case.k,
    }
    data_error = None
    try:
        prepared = prepare_case(case)
        tree = parse_newick(prepared.newick)
    except (OSError, ValueError) as error:
        data_error = f"DATA_ERROR: {error}"
    else:
        truth = prepared.reference_labels
        distances = gene_distances(tree)
        case_fields["N"] = len(tree.genes)
        case_fields["overlap_O"] = overlap_index(distances, tree.gene_names, truth)
        case_fields["truth_convex"] = is_reachable(tree, groups_of(truth), 1)

    rows = []
    for method in method_ids:
        spec = METHODS[method]
        row = case_fields.copy()
        row["method"] = method
        row["method_name"] = spec.name
        rows.append(row)
        if data_error is not None:
            row["status"] = data_error
            continue

        started = perf_counter()
        try:
            prediction = run_method(method, prepared.newick, case.k)
            row["status"] = "ok"
        except MethodFailure as exc:
            row["status"] = exc.status
        except Exception as exc:
            row["status"] = f"ERROR: {type(exc).__name__}: {exc}"
        row["predict_s"] = perf_counter() - started
        if row["status"] != "ok":
            continue

        try:
            row.update(label_metrics(prediction, truth))
        except ValueError as error:
            row["status"] = f"LABEL_MISMATCH: {error}"
            continue

        if row["k_observed"] != case.k:
            row["status"] = "K_MISMATCH"
        elif spec.objective:
            diagnosis = dp_error_class(tree, prediction, truth, spec.objective, spec.min_size, distances)
            row.update(diagnosis)
    return rows
