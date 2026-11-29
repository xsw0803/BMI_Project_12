"""Run every method on every case and write one results row per (case, method).

Usage (from the code/ directory):
    python -m benchmark.run_benchmark --cases cases.tsv --out results.tsv [--methods M1,B1,...]

Each tree is first re-written in an unrooted form (degree-2 root suppressed, fixed
re-rooting rule) so no method sees the simulated duplication root. Methods receive only
that Newick string and k; truth is used for input validation and evaluation. Failed runs are
kept with their status.
"""
from __future__ import annotations

import argparse
import csv
import math
import time
from pathlib import Path

from benchmark.cases import Case, load_cases
from benchmark.evaluate import (check_same_genes, dp_error_class, groups_of, label_metrics,
                                overlap_index, read_truth)
from benchmark.methods import METHODS, MethodFailure, run_method
from treecut.diagnostics import is_reachable
from treecut.tree_io import gene_distances, parse_newick, read_newick, unrooted_newick

COLUMNS = ("case_id", "base_id", "split", "scenario", "tree_kind", "method", "method_name",
           "N", "k_target", "k_observed", "status", "ari", "pair_precision", "pair_recall",
           "n_singletons", "overlap_O", "truth_convex", "truth_reachable", "cost_pred",
           "cost_truth", "error_class", "predict_s")


def evaluate_case(case: Case, method_ids: list[str]) -> list[dict]:
    base = {"case_id": case.case_id, "base_id": case.base_id, "split": case.split,
            "scenario": case.scenario, "tree_kind": case.tree_kind, "k_target": case.k}
    try:
        newick, _ = unrooted_newick(read_newick(case.tree_path))
        tree = parse_newick(newick)
        truth = read_truth(case.truth_path)
        check_same_genes({g: 0 for g in tree.gene_names}, truth, "tree")
        if len(set(truth.values())) != case.k:
            raise ValueError("number of truth families differs from k")
        if not 1 <= case.k <= len(tree.genes):
            raise ValueError("k is outside the number of tree leaves")
    except (OSError, ValueError) as exc:
        return [{**base, "method": m, "method_name": METHODS[m].name,
                 "status": f"DATA_ERROR: {exc}"} for m in method_ids]
    d = gene_distances(tree)
    shared = {**base, "N": len(tree.genes),
              "overlap_O": overlap_index(d, tree.gene_names, truth),
              "truth_convex": is_reachable(tree, groups_of(truth), 1)}
    rows = []
    for m in method_ids:
        spec = METHODS[m]
        row = {**shared, "method": m, "method_name": spec.name}
        t0 = time.perf_counter()
        try:
            pred = run_method(m, newick, case.k)
            check_same_genes(pred, truth)
            if len(set(pred.values())) != case.k:
                raise ValueError("prediction did not return exactly k groups")
            row["status"] = "ok"
        except MethodFailure as exc:
            row["status"] = exc.status
        except Exception as exc:  # keep unexpected failures in the table
            row["status"] = f"ERROR: {type(exc).__name__}: {exc}"
        row["predict_s"] = time.perf_counter() - t0
        if row["status"] == "ok":
            row.update(label_metrics(pred, truth))
            if spec.objective:
                row.update(dp_error_class(tree, pred, truth, spec.objective, spec.min_size, d))
        rows.append(row)
    return rows


def write_rows(rows: list[dict], path: str | Path) -> None:
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows([_fmt(row.get(c)) for c in COLUMNS] for row in rows)


def _fmt(x: object) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        return f"{x:.6g}"
    return str(x)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Project 12 benchmark driver")
    ap.add_argument("--cases", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--methods", default=",".join(METHODS))
    args = ap.parse_args(argv)
    method_ids = args.methods.split(",")
    unknown = set(method_ids) - set(METHODS)
    if unknown:
        raise SystemExit(f"unknown methods {sorted(unknown)}; choose from {list(METHODS)}")
    rows = []
    cases = load_cases(args.cases)
    for i, case in enumerate(cases, 1):
        rows.extend(evaluate_case(case, method_ids))
        print(f"[{i}/{len(cases)}] {case.case_id}", flush=True)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    write_rows(rows, args.out)
    bad = sum(r["status"] != "ok" for r in rows)
    print(f"wrote {len(rows)} rows to {args.out} ({bad} not ok)")


if __name__ == "__main__":
    main()
