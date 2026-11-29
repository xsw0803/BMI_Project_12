"""Summarise the current benchmark results by scenario and method.

Run from the project root, after generating the benchmark results
    python -m src.benchmark.summarize --results results/demo.tsv --out results/summary

Pseudocode
    Read the score table and group rows by scenario and method
    Summarise accuracy, runtime and DP diagnostics for each group
    Compare each method with M1 on cases where both have an ARI score
    Write the three summary tables
"""
import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

PRIMARY_METHOD = "M1"
BOOTSTRAP_REPLICATES = 2000
BOOTSTRAP_SEED = 20261125
NUMERIC = ("ari", "pair_precision", "pair_recall", "n_singletons", "overlap_O", "N",
           "predict_s", "cost_pred", "cost_truth")


def load_results(path):
    delimiter = "," if Path(path).suffix.lower() == ".csv" else "\t"
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        missing = {"case_id", "method", "scenario", "tree_kind", "status"} - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing result columns {sorted(missing)}")
        rows = list(reader)
    seen = set()
    for row in rows:
        row["split"] = row.get("split") or "unspecified"
        key = (row["case_id"], row["method"])
        if key in seen:
            raise ValueError(f"{path}: duplicate case and method {key}")
        seen.add(key)
        for column in NUMERIC:
            value = row.get(column)
            row[column] = math.nan if value in (None, "", "NA") else float(value)
    return rows


def mean_ci(values, rng):
    scores = np.asarray([value for value in values if math.isfinite(value)], dtype=float)
    if len(scores) == 0:
        return math.nan, math.nan, math.nan
    # Sample with replacement and get one mean per bootstrap sample.
    choices = rng.integers(0, len(scores), (BOOTSTRAP_REPLICATES, len(scores)))
    means = scores[choices].mean(axis=1)
    alpha = (1 - 0.95) / 2
    lower, upper = np.quantile(means, (alpha, 1 - alpha)).tolist()
    return float(scores.mean()), lower, upper


def ok_ari(rows):
    """(case_id, method) -> ARI for successful runs."""
    return {(r["case_id"], r["method"]): r["ari"] for r in rows
            if r["status"] == "ok" and math.isfinite(r["ari"])}


def mean_defined(rows, key):
    values = [row[key] for row in rows if math.isfinite(row[key])]
    return float(np.mean(values)) if values else math.nan


def paired(rows, ref, other):
    ari = ok_ari(rows)
    cases = sorted({r["case_id"] for r in rows})
    return [ari[(c, ref)] - ari[(c, other)] for c in cases
            if (c, ref) in ari and (c, other) in ari]


def by(rows, *columns):
    groups = {}
    for row in rows:
        key = tuple(row[column] for column in columns)
        if key not in groups:
            groups[key] = []
        groups[key].append(row)
    # Keep the output order and bootstrap draws consistent across runs.
    return dict(sorted(groups.items()))


def write_tsv(path, header, rows):
    def fmt(x):
        if isinstance(x, float):
            return "NA" if math.isnan(x) else f"{x:.4g}"
        return str(x)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow([fmt(value) for value in row])


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    try:
        rows = load_results(args.results)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    diagnostics_rows = []
    classes = ("correct", "tie", "objective_mismatch", "unreachable", "search_suboptimal")
    method_groups = by(rows, "split", "scenario", "tree_kind", "method")
    for (split, scenario, tree_kind, method), group in method_groups.items():
        successful = [row for row in group if row["status"] == "ok"]
        mean, lower, upper = mean_ci([row["ari"] for row in successful], rng)
        leaf_counts = [row["N"] for row in group if not math.isnan(row["N"])]
        runtimes = [row["predict_s"] for row in successful]
        summary_rows.append([
            split, scenario, tree_kind, method, len(group), len(successful),
            len(successful) / len(group), mean, lower, upper,
            mean_defined(successful, "pair_precision"), mean_defined(successful, "pair_recall"),
            mean_defined(successful, "n_singletons"),
            np.median(leaf_counts) if leaf_counts else math.nan,
            np.median(runtimes) if runtimes else math.nan,
        ])

        diagnosed = [row for row in successful if row.get("error_class") not in (None, "", "NA")]
        if not diagnosed:
            continue
        reachable = [row for row in diagnosed if row["truth_reachable"] == "yes"]
        n_optimal = sum(row["error_class"] in ("correct", "tie") for row in reachable)
        optimal_rate = n_optimal / len(reachable) if reachable else math.nan
        counts = [sum(row["error_class"] == name for row in diagnosed) for name in classes]
        diagnostics_rows.append([split, scenario, tree_kind, method, len(diagnosed),
                                 len(reachable), optimal_rate, *counts])
    write_tsv(out.joinpath("summary_by_scenario.tsv"),
              ["split", "scenario", "tree_kind", "method", "n_cases", "n_ok", "success_rate", "mean_ari",
               "ari_ci_low", "ari_ci_high", "mean_pair_precision", "mean_pair_recall",
               "mean_singletons", "median_N", "median_predict_s"], summary_rows)

    deltas = []
    for (split, scenario, tree_kind), group in by(rows, "split", "scenario", "tree_kind").items():
        # Keep methods in the same order as in the results file.
        comparators = []
        for row in group:
            method = row["method"]
            if method != PRIMARY_METHOD and method not in comparators:
                comparators.append(method)
        for comparator in comparators:
            differences = paired(group, PRIMARY_METHOD, comparator)
            if differences:
                deltas.append([split, scenario, tree_kind, PRIMARY_METHOD, comparator, len(differences),
                               *mean_ci(differences, rng)])
    write_tsv(out.joinpath("paired_delta.tsv"),
              ["split", "scenario", "tree_kind", "reference", "comparator",
               "n_common", "mean_dARI", "ci_low", "ci_high"], deltas)

    write_tsv(out.joinpath("dp_diagnostics.tsv"),
              ["split", "scenario", "tree_kind", "method", "n_ok",
               "n_reachable", "truth_optimal_rate", *classes], diagnostics_rows)

    print(f"tables written to {out}")


if __name__ == "__main__":
    main()
