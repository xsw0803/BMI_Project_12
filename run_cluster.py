'''
Run the simulation benchmark and cluster an optional Newick gene tree.

Run from the project root
    python run_cluster.py
If tree.nwk is present, enter k when prompted. For k = 2, the single-tree
results go in results/tree_k2.

Pseudocode
    run the benchmark on the prepared simulation data
    if tree.nwk exists:
        ask for k and find the best split into k groups
        write the gene assignments and cut edges under results
'''

import os

from src.benchmark.run_benchmark import main as run_benchmark
from src.input.gene_tree import read_newick
from src.tree_clustering.dp import solve


def main():
    run_benchmark()

    # Only ask for k when there is a single tree to cluster.
    tree_path = "tree.nwk"
    if not os.path.isfile(tree_path):
        return

    k = int(input("Number of clusters (k) = "))
    tree = read_newick(tree_path)
    part = solve(tree, k)
    if part is None:
        print(f"Cannot split this tree into {k} groups of at least 2 genes.")
        return

    # Create the output directory once clustering succeeds.
    output_dir = f"results/tree_k{k}"
    os.makedirs(output_dir, exist_ok=True)

    # Write one row per gene in the order it appears in the input tree.
    clusters_path = f"{output_dir}/clusters.tsv"
    with open(clusters_path, "w") as f:
        print("gene_id\tcluster_id", file=f)
        for gene in tree.gene_names:
            print(gene, part["labels"][gene], sep="\t", file=f)

    # Each cut is the branch from a child node to its parent.
    cut_edges_path = f"{output_dir}/cut_edges.tsv"
    with open(cut_edges_path, "w") as f:
        print("child_node\tparent_node\tlength", file=f)
        for child in part["cut_edges"]:
            print(child, tree.parent[child], tree.length[child], sep="\t", file=f)
    print(f"Results written to {output_dir}.")


if __name__ == "__main__":
    main()
