"""Measure the median runtime for each tree and method.

Run from the project root
    python -m src.benchmark.runtime_scaling --cases data/examples/cases.tsv --out results/runtime.tsv

Pseudocode
    Load each benchmark tree and select the methods to measure
    Run each method several times on the same tree
    Write the median runtime and the method status
"""

import argparse
import statistics
import time
from pathlib import Path

from src.benchmark.method_registry import MethodFailure, add_methods_argument, run_method
from src.dataset_io.prepare_case import anonymous_tree
from src.dataset_io.simulated_datasets import add_case_arguments, cases_from_args
from src.dataset_io.tree_io import unrooted_newick


def main(argv=None):
    parser = argparse.ArgumentParser()
    add_case_arguments(parser)
    parser.add_argument("--out", required=True)
    add_methods_argument(parser)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args(argv)
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    cases = cases_from_args(parser, args)
    output_path = Path(args.out)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as output:
        print("case_id\tmethod\tN\tk\tstatus\tmedian_s", file=output)
        for case in cases:
            tree, _ = anonymous_tree(case)
            newick, _ = unrooted_newick(tree)
            n_genes = len(tree.genes)
            for method in args.methods:
                times, status = [], "ok"
                try:
                    for _ in range(args.repeats):
                        start = time.perf_counter()
                        run_method(method, newick, case.k)
                        times.append(time.perf_counter() - start)
                except MethodFailure as exc:
                    status = exc.status
                median_time = statistics.median(times) if times else float("nan")
                print(case.case_id, method, n_genes, case.k, status, f"{median_time:.6g}",
                      sep="\t", file=output)


if __name__ == "__main__":
    main()
