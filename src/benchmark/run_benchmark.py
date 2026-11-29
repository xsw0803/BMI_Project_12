"""Run every method on every case and write one results row per (case, method).

Run from the project root
    python -m src.benchmark.run_benchmark --cases data/examples/cases.tsv --out results/demo.tsv

Pseudocode
    Read the requested sample source and method IDs
    Score the methods for every sample
    Write one row per method and sample
"""
import argparse
import csv
import math
import sys
from pathlib import Path

from src.benchmark.evaluate_cases import evaluate_case
from src.benchmark.method_registry import add_methods_argument
from src.dataset_io.simulated_datasets import add_case_arguments, cases_from_args

COLUMNS = ("case_id", "base_id", "split", "scenario", "tree_kind", "method", "method_name",
           "N", "k_target", "k_observed", "status", "ari", "pair_precision", "pair_recall",
           "exact_recovery", "n_singletons", "overlap_O", "truth_convex", "truth_reachable", "cost_pred",
           "cost_truth", "error_class", "predict_s")


def write_rows(rows, path):
    delimiter = "," if Path(path).suffix.lower() == ".csv" else "\t"
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter=delimiter, lineterminator="\n")
        writer.writerow(COLUMNS)
        for row in rows:
            values = [_format_value(row.get(column)) for column in COLUMNS]
            writer.writerow(values)


def _format_value(value):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NA"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def main(argv=None):
    parser = argparse.ArgumentParser()
    add_case_arguments(parser)
    parser.add_argument("--out", required=True)
    add_methods_argument(parser)
    args = parser.parse_args(argv)
    rows = []
    try:
        for case in cases_from_args(parser, args):
            rows.extend(evaluate_case(case, args.methods))
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return

    output_path = Path(args.out)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    write_rows(rows, output_path)
    failed = sum(row["status"] != "ok" for row in rows)
    print(f"wrote {len(rows)} rows to {args.out} ({failed} not ok)")


if __name__ == "__main__":
    main()
