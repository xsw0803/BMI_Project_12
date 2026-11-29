"""Runtime and peak memory per method (median of repeated runs, same machine).

Usage: python -m benchmark.runtime_scaling --cases cases.tsv --out runtime.tsv [--repeats 3]
Peak memory is measured with tracemalloc in a separate run (Python allocations only,
including NumPy arrays). Prints the log-log slope of median time against N per method.
"""
from __future__ import annotations

import argparse
import statistics
import time
import tracemalloc
from pathlib import Path

import numpy as np

from benchmark.cases import load_cases
from benchmark.methods import METHODS, MethodFailure, run_method
from treecut.tree_io import parse_newick, read_newick, unrooted_newick


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cases", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--methods", default=",".join(METHODS))
    ap.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args(argv)
    if args.repeats < 1:
        ap.error("--repeats must be positive")
    method_ids = args.methods.split(",")
    if set(method_ids) - METHODS.keys():
        ap.error(f"--methods must be chosen from {', '.join(METHODS)}")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    points: dict[tuple[str, int], list[tuple[int, float]]] = {}
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("case_id\tmethod\tN\tk\tstatus\tmedian_s\tpeak_MB\n")
        for case in load_cases(args.cases):
            nwk, _ = unrooted_newick(read_newick(case.tree_path))
            n = len(parse_newick(nwk).genes)
            for m in method_ids:
                times, status = [], "ok"
                try:
                    for _ in range(args.repeats):
                        t0 = time.perf_counter()
                        run_method(m, nwk, case.k)
                        times.append(time.perf_counter() - t0)
                    tracemalloc.start()
                    run_method(m, nwk, case.k)
                    peak = tracemalloc.get_traced_memory()[1] / 2**20
                except MethodFailure as exc:
                    status, peak = exc.status, float("nan")
                finally:
                    if tracemalloc.is_tracing():
                        tracemalloc.stop()
                med = statistics.median(times) if times else float("nan")
                if status == "ok":
                    points.setdefault((m, case.k), []).append((n, med))
                f.write(f"{case.case_id}\t{m}\t{n}\t{case.k}\t{status}\t{med:.6g}\t{peak:.4g}\n")
    for (m, k), pts in sorted(points.items()):
        if len({n for n, _ in pts}) >= 2:
            slope = np.polyfit(np.log([n for n, _ in pts]), np.log([t for _, t in pts]), 1)[0]
            print(f"{m:3s} {METHODS[m].name:26s} k={k} log-log slope of time vs N: {slope:.2f}")


if __name__ == "__main__":
    main()
