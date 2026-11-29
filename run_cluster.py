"""Cluster one Newick gene tree into k groups.

Run from the project root
    python run_cluster.py --tree data/examples/demo.nwk --k 2 --out results/demo

The defaults are --objective q and --min-size 2, as in benchmark method M1.
Use --objective pd for the cost function used by M2.

Pseudocode
    Read the command-line arguments
    Load the Newick tree
    Use dynamic programming to find the best split into k groups
    If loading or clustering fails, print the error and stop
    Create the output directory
    Write the gene assignments to clusters.tsv
    Write the cut edges to cut_edges.tsv
"""

import argparse
import sys
from pathlib import Path

from src.dataset_io.tree_io import genes_below, read_newick
from src.tree_clustering.dp import solve


def main(argv=None):
    # Read the parameters passed in the terminal
    parser = argparse.ArgumentParser()
    parser.add_argument("--tree", required=True)
    parser.add_argument("--k", required=True, type=int)
    parser.add_argument("--out", required=True)
    parser.add_argument("--objective", default="q", choices=["q", "pd"])
    parser.add_argument("--min-size", default=2, type=int)
    args = parser.parse_args(argv)

    # Read the tree and run the clustering.
    try:
        tree = read_newick(args.tree)
        part = solve(tree, args.k, args.objective, args.min_size)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return

    # Create the output directory once clustering succeeds.
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # Write one row per gene in the order it appears in the input tree.
    clusters_path = out.joinpath("clusters.tsv")
    with open(clusters_path, "w", encoding="utf-8") as f:
        print("gene_id\tcluster_id", file=f)
        for gene in tree.gene_names:
            print(gene, part.labels[gene], sep="\t", file=f)

    # Each cut edge uses its child node ID. List the genes below that child.
    cut_edges_path = out.joinpath("cut_edges.tsv")
    below = genes_below(tree)
    with open(cut_edges_path, "w", encoding="utf-8") as f:
        print("edge_id\tchild_node\tparent_node\tlength\tgenes_below", file=f)
        for edge in part.cut_edges:
            parent = tree.parent[edge]
            length = tree.length[edge]
            leaf_names = ",".join(sorted(below[edge]))
            print(edge, edge, parent, length, leaf_names, sep="\t", file=f)


# Start the command when this file is run directly.
if __name__ == "__main__":
    main()
