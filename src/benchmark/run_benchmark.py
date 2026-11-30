"""Run the clustering methods on real or simulated trees.

Run from the project root
    python -m src.benchmark.run_benchmark --cases data/examples/cases.tsv --out results/demo.tsv

Pseudocode
    Read the list of samples or a single simulation folder
    Give the genes anonymous IDs and match them with the reference labels
    Run each method on the same tree and record its time
    Compare the predicted groups with the reference families
    Save one row per sample and method
"""
import argparse
import csv
import json
import math
import random
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

import numpy as np
from sklearn.metrics import adjusted_rand_score

from src.benchmark.baselines import longest_edges, treecluster_max, upgma, ward_sqrt
from src.input.gene_tree import Tree, gene_distances, parse_newick, read_newick, unrooted_newick
from src.tree_clustering.diagnostics import is_reachable, partition_cost
from src.tree_clustering.dp import NoLegalPartition, solve

METHODS = {
    "M1": {"name": "q-DP, min size 2 (main)", "objective": "q", "min_size": 2},
    "B1": {"name": "longest edges", "predict": longest_edges},
    "B2": {"name": "Ward on sqrt(d)", "predict": ward_sqrt},
    "B3": {"name": "TreeCluster max", "predict": treecluster_max},
    "B4": {"name": "UPGMA", "predict": upgma},
    "M2": {"name": "PD-DP, min size 2", "objective": "pd", "min_size": 2},
    "A1": {"name": "q-DP, min size 1", "objective": "q", "min_size": 1},
}

COLUMNS = ("case_id", "base_id", "split", "scenario", "tree_kind", "method", "method_name",
           "N", "k_target", "k_observed", "status", "ari", "pair_precision", "pair_recall",
           "exact_recovery", "n_singletons", "overlap_O", "truth_convex", "truth_reachable", "cost_pred",
           "cost_truth", "error_class", "predict_s")
COST_TOL = 1e-9


def read_tsv(path):
    with open(path, encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def load_simulated_case(folder, base_id=None, split="development", tree_path=None):
    metadata_path = folder.joinpath("metadata.json")
    metadata = json.loads(metadata_path.read_bytes())
    base_id = base_id or folder.name
    case_id = base_id
    tree_kind = "simulated_true"
    if tree_path is None:
        tree_path = folder.joinpath("true_gene_tree.nwk")
    else:
        case_id += "/inferred"
        tree_kind = "simulated_inferred"
    return {
        "case_id": case_id, "base_id": base_id, "split": split,
        "scenario": base_id.rpartition("/")[0] or "simulated", "tree_kind": tree_kind,
        "tree_path": tree_path, "truth_path": folder.joinpath("labels.tsv"),
        "k": int(metadata["family_count"]), "label_columns": ("leaf", "family"),
    }


def load_cases(args):
    cases = []
    if args.cases is not None:
        folder = args.cases.parent
        for case in read_tsv(args.cases):
            case["tree_path"] = folder.joinpath(case["tree_path"])
            case["truth_path"] = folder.joinpath(case["truth_path"])
            case["k"] = int(case["k"])
            case["label_columns"] = ("gene_id", "family_id")
            cases.append(case)
    elif args.manifest is not None:
        for row in read_tsv(args.manifest):
            folder = args.manifest.parent.joinpath(row["folder"])
            case = load_simulated_case(folder, row["folder"], args.split or "development")
            reported_k = row.get("k")
            if reported_k and int(reported_k) != case["k"]:
                print(f"k differs from metadata for {row['folder']}", file=sys.stderr)
                return None
            if row.get("experiment") and row.get("condition"):
                case["scenario"] = f"{row['experiment']}/k{case['k']}/{row['condition']}"
            cases.append(case)
    else:
        cases.append(load_simulated_case(args.simulated, split=args.split or "development",
                                         tree_path=args.tree))
    return cases


def read_truth(path, columns=("gene_id", "family_id")):
    gene_column, family_column = columns
    labels = {}
    for row in read_tsv(path):
        gene = row.get(gene_column)
        family = row.get(family_column)
        if not gene or not family or gene in labels:
            return None
        labels[gene] = family
    return labels


def prepare_case(case):
    tree = read_newick(case["tree_path"])
    truth = read_truth(case["truth_path"], case["label_columns"])
    if truth is None:
        return {"problem": "reference labels contain missing or duplicate entries"}
    if set(tree.gene_names) != set(truth):
        return {"problem": "tree and reference labels contain different genes"}
    if len(set(truth.values())) != case["k"]:
        return {"problem": "number of truth families differs from k"}
    if not 1 <= case["k"] <= len(tree.genes):
        return {"problem": "k is outside the number of tree leaves"}

    # The same sample gets the same anonymous IDs in every tree version.
    genes = sorted(tree.gene_names)
    random.Random(case["base_id"]).shuffle(genes)
    aliases = {}
    for index, gene in enumerate(genes, 1):
        aliases[gene] = f"gene_{index:06d}"
    names = list(tree.names)
    for node in tree.genes:
        names[node] = aliases[names[node]]
    renamed_tree = Tree(tuple(names), tree.parent, tree.length, tree.is_gene, tree.genes)
    newick = unrooted_newick(renamed_tree)[0]
    labels = {}
    for gene, family in truth.items():
        labels[aliases[gene]] = family
    return {"newick": newick, "tree": parse_newick(newick), "labels": labels, "aliases": aliases}


def evaluate_case(case, method_ids):
    k = case["k"]
    sample = {
        "case_id": case["case_id"], "base_id": case["base_id"], "split": case["split"],
        "scenario": case["scenario"], "tree_kind": case["tree_kind"], "k_target": k,
    }
    try:
        prepared = prepare_case(case)
    except (OSError, ValueError, IndexError) as problem:
        prepared = {"problem": str(problem)}
    if "problem" not in prepared:
        newick = prepared["newick"]
        tree = prepared["tree"]
        truth = prepared["labels"]
        distances = gene_distances(tree)
        sample["N"] = len(tree.genes)
        sample["overlap_O"] = overlap_index(distances, tree.gene_names, truth)
        sample["truth_convex"] = is_reachable(tree, groups_of(truth), 1)

    rows = []
    for method_id in method_ids:
        method = METHODS[method_id]
        row = sample.copy()
        row["method"] = method_id
        row["method_name"] = method["name"]
        rows.append(row)
        if "problem" in prepared:
            row["status"] = "DATA_ERROR: " + prepared["problem"]
            continue

        # Time the clustering call. Scoring happens after the timer stops.
        row["status"] = "ok"
        started = perf_counter()
        try:
            if "objective" in method:
                prediction = solve(tree, k, method["objective"], method["min_size"]).labels
            else:
                prediction = method["predict"](newick, k)
        except NoLegalPartition:
            row["status"] = "NO_LEGAL_PARTITION"
        row["predict_s"] = perf_counter() - started
        if row["status"] != "ok":
            continue
        if prediction is None:
            row["status"] = "K_UNATTAINABLE"
            continue

        scores = label_metrics(prediction, truth)
        if scores is None:
            row["status"] = "LABEL_MISMATCH"
            continue
        row.update(scores)
        if scores["k_observed"] != k:
            row["status"] = "K_MISMATCH"
        elif "objective" in method:
            row.update(dp_error_class(tree, prediction, truth, method["objective"],
                                      method["min_size"], distances))
    return rows


def label_metrics(prediction, truth):
    """Compare the predicted groups with the reference families by gene ID."""
    if set(prediction) != set(truth):
        return None
    predicted = []
    reference = []
    for gene in sorted(truth):
        predicted.append(str(prediction[gene]))
        reference.append(str(truth[gene]))

    predicted_sizes = Counter(predicted).values()
    reference_sizes = Counter(reference).values()
    # A pair agrees when both genes share a predicted group and a reference family.
    shared_sizes = Counter(zip(predicted, reference)).values()
    shared_pairs = count_pairs(shared_sizes)
    predicted_pairs = count_pairs(predicted_sizes)
    reference_pairs = count_pairs(reference_sizes)

    precision = math.nan
    recall = math.nan
    if predicted_pairs:
        precision = shared_pairs / predicted_pairs
    if reference_pairs:
        recall = shared_pairs / reference_pairs
    singletons = 0
    for size in predicted_sizes:
        if size == 1:
            singletons += 1
    return {
        "ari": float(adjusted_rand_score(reference, predicted)),
        "pair_precision": precision,
        "pair_recall": recall,
        "exact_recovery": shared_pairs == predicted_pairs == reference_pairs,
        "k_observed": len(predicted_sizes),
        "n_singletons": singletons,
    }


def count_pairs(group_sizes):
    pairs = 0
    for size in group_sizes:
        pairs += size * (size - 1) // 2
    return pairs


def overlap_index(distances, gene_names, truth):
    """Compare within-family and between-family distances. Zero means separated."""
    labels = []
    for gene in gene_names:
        labels.append(truth[gene])
    families = np.array(labels)
    first, second = np.triu_indices(len(gene_names), 1)
    same_family = families[first] == families[second]
    pair_distances = distances[first, second]
    within = pair_distances[same_family]
    between = np.sort(pair_distances[~same_family])
    if len(within) == 0 or len(between) == 0:
        return math.nan

    # Count the shorter between-family distances and give ties half weight.
    smaller = np.searchsorted(between, within, side="left")
    smaller_or_equal = np.searchsorted(between, within, side="right")
    ties = smaller_or_equal - smaller
    return float((smaller + 0.5 * ties).sum() / (len(within) * len(between)))


def groups_of(labels):
    groups = {}
    for gene, label in labels.items():
        if label not in groups:
            groups[label] = set()
        groups[label].add(gene)
    return list(groups.values())


def dp_error_class(tree, prediction, truth, objective, min_size, distances):
    """Compare the two partitions and check if DP could recover the reference."""
    predicted_groups = groups_of(prediction)
    reference_groups = groups_of(truth)
    reachable = is_reachable(tree, reference_groups, min_size)
    cost_pred = partition_cost(tree, predicted_groups, objective, distances)
    cost_truth = partition_cost(tree, reference_groups, objective, distances)
    # Sort both the gene names and the groups so labels and order do not matter.
    predicted = []
    for group in predicted_groups:
        predicted.append(sorted(group))
    predicted.sort()
    reference = []
    for group in reference_groups:
        reference.append(sorted(group))
    reference.sort()
    tolerance = COST_TOL * max(abs(cost_truth), abs(cost_pred))
    if predicted == reference:
        error_class = "correct"
    elif not reachable:
        error_class = "unreachable"
    elif cost_truth > cost_pred + tolerance:
        error_class = "objective_mismatch"
    elif cost_truth >= cost_pred - tolerance:
        error_class = "tie"
    else:
        error_class = "search_suboptimal"
    return {"truth_reachable": reachable, "cost_pred": cost_pred,
            "cost_truth": cost_truth, "error_class": error_class}


def write_rows(rows, path):
    delimiter = "\t"
    if path.suffix.lower() == ".csv":
        delimiter = ","
    with open(path, "w", newline="") as file:
        writer = csv.writer(file, delimiter=delimiter, lineterminator="\n")
        writer.writerow(COLUMNS)
        for row in rows:
            values = []
            for column in COLUMNS:
                values.append(format_value(row.get(column)))
            writer.writerow(values)


def format_value(value):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NA"
    if isinstance(value, bool):
        if value:
            return "yes"
        return "no"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def main(argv=None):
    parser = argparse.ArgumentParser()
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--cases", type=Path)
    source.add_argument("--manifest", type=Path)
    source.add_argument("--simulated", type=Path)
    parser.add_argument("--tree", type=Path)
    parser.add_argument("--split", choices=("development", "test"))
    parser.add_argument("--methods")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.tree is not None and args.simulated is None:
        print("--tree requires --simulated", file=sys.stderr)
        return
    if args.cases is not None and args.split is not None:
        print("--split comes from the --cases file", file=sys.stderr)
        return

    method_ids = list(METHODS)
    if args.methods is not None:
        method_ids = []
        for value in args.methods.split(","):
            method_id = value.strip()
            if method_id not in METHODS or method_id in method_ids:
                print(f"Unknown or repeated method {method_id}. Choose from {', '.join(METHODS)}.",
                      file=sys.stderr)
                return
            method_ids.append(method_id)

    rows = []
    case_ids = set()
    try:
        cases = load_cases(args)
        if cases is None:
            return
        for case in cases:
            case_id = case["case_id"]
            if case_id in case_ids:
                print(f"Duplicate sample ID {case_id}.", file=sys.stderr)
                return
            case_ids.add(case_id)
        for case in cases:
            rows.extend(evaluate_case(case, method_ids))
    except (OSError, KeyError, ValueError) as problem:
        print(problem, file=sys.stderr)
        return

    args.out.parent.mkdir(parents=True, exist_ok=True)
    write_rows(rows, args.out)
    print(f"Wrote {len(rows)} rows to {args.out}.")


if __name__ == "__main__":
    main()
