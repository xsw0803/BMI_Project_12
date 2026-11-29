"""Cluster one gene tree into k groups with the exact edge-cut DP.

Usage:
    python run_cluster.py --tree tree.nwk --k 4 --out results/ [--objective q] [--min-size 2]

Reads only the tree and k (no species or truth files). Writes to --out:
    clusters.tsv   gene_id, cluster_id (one row per gene; ids ordered by smallest gene_id)
    cut_edges.tsv  edge_id, child_node, parent_node, length, genes_below (child side)
    run.json       inputs, status, objective value, per-cluster costs, runtime
Exit code 0 on success, 1 if the tree or k is invalid or no legal partition exists.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

import treecut
from treecut.diagnostics import cluster_costs
from treecut.dp import NoLegalPartition, solve
from treecut.tree_io import TreeFormatError, genes_below, parse_newick


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tree", required=True, help="Newick file with branch lengths")
    ap.add_argument("--k", required=True, type=int, help="number of clusters")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--objective", default="q", choices=["q", "pd"])
    ap.add_argument("--min-size", default=2, type=int, help="minimum genes per cluster")
    args = ap.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    run = {
        "method": f"treecut-{treecut.__version__}", "objective": args.objective,
        "min_size": args.min_size, "k": args.k, "tree": str(args.tree),
        "python": platform.python_version(), "numpy": np.__version__,
    }
    if args.min_size < 1:
        return _fail(out, run, "INVALID_MIN_SIZE", ValueError("min-size must be >= 1"))
    t0 = time.perf_counter()
    try:
        raw = Path(args.tree).read_bytes()
        run["tree_sha256"] = hashlib.sha256(raw).hexdigest()
        tree = parse_newick(raw.decode("utf-8"))
        run["N"] = len(tree.genes)
        part = solve(tree, args.k, args.objective, args.min_size)
    except OSError as exc:
        return _fail(out, run, "INPUT_ERROR", exc)
    except (TreeFormatError, UnicodeError) as exc:
        return _fail(out, run, "PARSE_ERROR", exc)
    except NoLegalPartition as exc:
        return _fail(out, run, "NO_LEGAL_PARTITION", exc)
    except ValueError as exc:
        return _fail(out, run, "INVALID_K", exc)
    run["runtime_s"] = round(time.perf_counter() - t0, 4)

    groups: dict[int, list[str]] = {}
    for gene, cid in part.labels.items():
        groups.setdefault(cid, []).append(gene)
    costs = cluster_costs(tree, [groups[c] for c in sorted(groups)], args.objective)
    run.update(status="DEGENERATE_ZERO_DISTANCE" if part.degenerate else "ok",
               cost=part.cost, cluster_sizes=[len(groups[c]) for c in sorted(groups)],
               cluster_costs=costs, n_cut_edges=len(part.cut_edges), dp_root=0)

    with open(out / "clusters.tsv", "w", encoding="utf-8") as f:
        f.write("gene_id\tcluster_id\n")
        for gene in tree.gene_names:
            f.write(f"{gene}\t{part.labels[gene]}\n")
    below = genes_below(tree)
    with open(out / "cut_edges.tsv", "w", encoding="utf-8") as f:
        f.write("edge_id\tchild_node\tparent_node\tlength\tgenes_below\n")
        for e in part.cut_edges:
            f.write(f"{e}\t{e}\t{tree.parent[e]}\t{tree.length[e]!r}\t"
                    f"{','.join(sorted(below[e]))}\n")
    (out / "run.json").write_text(json.dumps(run, indent=2), encoding="utf-8")
    return 0


def _fail(out: Path, run: dict, status: str, exc: Exception) -> int:
    for name in ("clusters.tsv", "cut_edges.tsv"):
        (out / name).unlink(missing_ok=True)
    run.update(status=status, message=str(exc))
    (out / "run.json").write_text(json.dumps(run, indent=2), encoding="utf-8")
    print(f"{status}: {exc}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
