"""Make summary tables from the benchmark scores.

Run from the project root
    python -m src.benchmark.summarize --results results/demo.tsv --out results/summary

Pseudocode
    Group the scores by scenario and method
    Calculate averages, median times and counts of DP outcomes
    Compare each method with M1 on the same samples
    Write the three summary tables
"""
import argparse
import csv
import math
import sys
from pathlib import Path
from statistics import mean, median

DIAGNOSES = ("correct", "tie", "objective_mismatch", "unreachable", "search_suboptimal")
SUMMARY_COLUMNS = (
    "split", "scenario", "tree_kind", "method", "n_cases", "n_ok", "success_rate",
    "mean_ari", "mean_pair_precision", "mean_pair_recall", "mean_singletons",
    "median_N", "median_predict_s",
)
PAIR_COLUMNS = ("split", "scenario", "tree_kind", "reference", "comparator", "n_common", "mean_dARI")
DIAGNOSIS_COLUMNS = ("split", "scenario", "tree_kind", "method", "n_ok",
                     "n_reachable", "truth_optimal_rate") + DIAGNOSES


def read_results(path):
    delimiter = "\t"
    if path.suffix.lower() == ".csv":
        delimiter = ","
    with open(path, newline="") as file:
        reader = csv.DictReader(file, delimiter=delimiter)
        required = {"case_id", "method", "scenario", "tree_kind", "status"}
        if not required.issubset(reader.fieldnames or []):
            print(f"Missing columns in {path}.", file=sys.stderr)
            return None
        rows = list(reader)

    seen = set()
    for row in rows:
        key = (row["case_id"], row["method"])
        if key in seen:
            print(f"Repeated sample and method {key}.", file=sys.stderr)
            return None
        seen.add(key)
        row["split"] = row.get("split") or "unspecified"
    return rows


def read_number(row, column):
    value = row.get(column)
    if value in (None, "", "NA"):
        return None
    number = float(value)
    if math.isfinite(number):
        return number
    return None


def numbers(rows, column):
    values = []
    for row in rows:
        number = read_number(row, column)
        if number is not None:
            values.append(number)
    return values


def average(rows, column):
    values = numbers(rows, column)
    if values:
        return mean(values)
    return None


def summarize_methods(rows):
    groups = {}
    for row in rows:
        key = (row["split"], row["scenario"], row["tree_kind"], row["method"])
        if key not in groups:
            groups[key] = []
        groups[key].append(row)

    summaries = []
    diagnostics = []
    for key in sorted(groups):
        group = groups[key]
        successful = []
        counts = dict.fromkeys(DIAGNOSES, 0)
        n_diagnosed = 0
        n_reachable = 0
        n_optimal = 0
        for row in group:
            if row["status"] != "ok":
                continue
            successful.append(row)
            reason = row.get("error_class")
            if reason in (None, "", "NA"):
                continue
            n_diagnosed += 1
            if reason in counts:
                counts[reason] += 1
            if row["truth_reachable"] == "yes":
                n_reachable += 1
                if reason in ("correct", "tie"):
                    n_optimal += 1

        leaf_counts = numbers(group, "N")
        times = numbers(successful, "predict_s")
        median_leaves = None
        median_time = None
        if leaf_counts:
            median_leaves = median(leaf_counts)
        if times:
            median_time = median(times)
        summaries.append(list(key) + [
            len(group), len(successful), len(successful) / len(group),
            average(successful, "ari"), average(successful, "pair_precision"),
            average(successful, "pair_recall"), average(successful, "n_singletons"),
            median_leaves, median_time,
        ])
        if n_diagnosed:
            optimal_rate = None
            if n_reachable:
                optimal_rate = n_optimal / n_reachable
            diagnostics.append(list(key) + [n_diagnosed, n_reachable, optimal_rate] + list(counts.values()))
    return summaries, diagnostics


def compare_with_m1(rows):
    groups = {}
    for row in rows:
        key = (row["split"], row["scenario"], row["tree_kind"])
        if key not in groups:
            groups[key] = {}
        methods = groups[key]
        method_id = row["method"]
        if method_id not in methods:
            methods[method_id] = {}
        if row["status"] == "ok":
            score = read_number(row, "ari")
            if score is not None:
                methods[method_id][row["case_id"]] = score

    comparisons = []
    for key in sorted(groups):
        methods = groups[key]
        reference = methods.get("M1", {})
        for method_id, scores in methods.items():
            if method_id == "M1":
                continue
            differences = []
            for case_id in sorted(reference):
                if case_id in scores:
                    differences.append(reference[case_id] - scores[case_id])
            if differences:
                comparisons.append(list(key) + ["M1", method_id, len(differences), mean(differences)])
    return comparisons


def write_table(path, columns, rows):
    with open(path, "w", newline="") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            values = []
            for value in row:
                if value is None:
                    values.append("NA")
                elif isinstance(value, float):
                    values.append(f"{value:.4g}")
                else:
                    values.append(value)
            writer.writerow(values)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        rows = read_results(args.results)
        if rows is None:
            return
        summaries, diagnostics = summarize_methods(rows)
        comparisons = compare_with_m1(rows)
    except (OSError, ValueError, KeyError) as problem:
        print(problem, file=sys.stderr)
        return

    args.out.mkdir(parents=True, exist_ok=True)
    write_table(args.out.joinpath("summary_by_scenario.tsv"), SUMMARY_COLUMNS, summaries)
    write_table(args.out.joinpath("paired_delta.tsv"), PAIR_COLUMNS, comparisons)
    write_table(args.out.joinpath("dp_diagnostics.tsv"), DIAGNOSIS_COLUMNS, diagnostics)
    print(f"Wrote summary tables to {args.out}.")


if __name__ == "__main__":
    main()
