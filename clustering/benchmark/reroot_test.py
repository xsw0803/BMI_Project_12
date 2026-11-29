"""Rooting sensitivity: does a method's partition change when the same unrooted tree is
written with a different root vertex?

Usage: python -m benchmark.reroot_test --cases cases.tsv --out reroot.tsv [--n-roots 3]
The exact DP is root-independent by construction (except between tied optima).
"""
from __future__ import annotations

import argparse
import random
import zlib
from pathlib import Path

from benchmark.cases import load_cases
from benchmark.methods import METHODS, MethodFailure, run_method
from treecut.tree_io import read_newick, unrooted_newick


def partition(labels: dict[str, int]) -> frozenset[frozenset[str]]:
    groups: dict[int, set[str]] = {}
    for g, c in labels.items():
        groups.setdefault(c, set()).add(g)
    return frozenset(frozenset(s) for s in groups.values())


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cases", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--methods", default=",".join(METHODS))
    ap.add_argument("--n-roots", type=int, default=3)
    args = ap.parse_args(argv)
    if args.n_roots < 1:
        ap.error("--n-roots must be positive")
    method_ids = args.methods.split(",")
    if set(method_ids) - METHODS.keys():
        ap.error(f"--methods must be chosen from {', '.join(METHODS)}")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    totals = {m: [0, 0, 0] for m in method_ids}  # tested, changed, failed
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("case_id\tmethod\tn_roots_tested\tn_changed\tn_failed\treference_status\n")
        for case in load_cases(args.cases):
            tree = read_newick(case.tree_path)
            base_nwk, n_internal = unrooted_newick(tree)
            rng = random.Random(zlib.crc32(case.case_id.encode()))
            others = rng.sample(range(n_internal), min(args.n_roots + 1, n_internal))
            variants = [nwk for nwk in (unrooted_newick(tree, r)[0] for r in others)
                        if nwk != base_nwk][: args.n_roots]
            for m in method_ids:
                changed = failed = 0
                try:
                    ref = partition(run_method(m, base_nwk, case.k))
                    status = "ok"
                except MethodFailure as exc:
                    ref, status = None, exc.status
                for nwk in variants:
                    try:
                        predicted = partition(run_method(m, nwk, case.k))
                        if ref is not None:
                            changed += predicted != ref
                    except MethodFailure:
                        failed += 1
                changed_value = changed if ref is not None else "NA"
                f.write(f"{case.case_id}\t{m}\t{len(variants)}\t{changed_value}\t{failed}\t{status}\n")
                for i, x in enumerate((len(variants), changed, failed)):
                    totals[m][i] += x
    for m, (tested, changed, failed) in totals.items():
        print(f"{m:3s} {METHODS[m].name:26s} re-rootings {tested:5d}  "
              f"partition changed {changed:5d}  failed {failed:5d}")


if __name__ == "__main__":
    main()
