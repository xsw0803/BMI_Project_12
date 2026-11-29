"""Check whether changing the root affects the clustering.

Run from the project root
    python -m src.benchmark.reroot_test --cases data/examples/cases.tsv --out results/reroot.tsv

Pseudocode
    Load each tree and choose some alternative roots
    Run each method on the original version and on each alternative
    Count changed partitions and failed runs
    Write the counts for every sample and method
"""
import argparse
import random
from pathlib import Path

from src.benchmark.method_registry import METHODS, MethodFailure, add_methods_argument, run_method
from src.dataset_io.prepare_case import anonymous_tree
from src.dataset_io.simulated_datasets import add_case_arguments, cases_from_args
from src.dataset_io.tree_io import unrooted_newick
from src.evaluation.metrics import groups_of


def partition(labels):
    return frozenset(frozenset(group) for group in groups_of(labels))


def main(argv=None):
    parser = argparse.ArgumentParser()
    add_case_arguments(parser)
    parser.add_argument("--out", required=True)
    add_methods_argument(parser)
    parser.add_argument("--n-roots", type=int, default=3)
    args = parser.parse_args(argv)
    if args.n_roots < 1:
        parser.error("--n-roots must be positive")
    cases = cases_from_args(parser, args)
    output_path = Path(args.out)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    totals = {method: {"tested": 0, "changed": 0, "failed": 0} for method in args.methods}
    with open(output_path, "w", encoding="utf-8") as output:
        print("case_id\tmethod\tn_roots_tested\tn_changed\tn_failed\treference_status", file=output)
        for case in cases:
            tree, _ = anonymous_tree(case)
            base_newick, n_internal = unrooted_newick(tree)
            rng = random.Random(case.case_id)
            root_candidates = rng.sample(range(n_internal), min(args.n_roots + 1, n_internal))
            variants = []
            for root in root_candidates:
                newick, _ = unrooted_newick(tree, root)
                if newick != base_newick:
                    variants.append(newick)
                if len(variants) == args.n_roots:
                    break
            for method in args.methods:
                changed = 0
                failed = 0
                try:
                    reference = partition(run_method(method, base_newick, case.k))
                    status = "ok"
                except MethodFailure as error:
                    reference = None
                    status = error.status
                for newick in variants:
                    try:
                        predicted = partition(run_method(method, newick, case.k))
                        if reference is not None and predicted != reference:
                            changed += 1
                    except MethodFailure:
                        failed += 1
                changed_value = changed if reference is not None else "NA"
                print(case.case_id, method, len(variants), changed_value, failed, status,
                      sep="\t", file=output)
                total = totals[method]
                total["tested"] += len(variants)
                total["changed"] += changed
                total["failed"] += failed
    for method, total in totals.items():
        print(f"{method} {METHODS[method].name}  "
              f"re-rootings {total['tested']}  changed {total['changed']}  failed {total['failed']}")


if __name__ == "__main__":
    main()
