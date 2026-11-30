'''
Cluster one Newick gene tree into k groups.

Put the input tree in tree.nwk and run from the project root
    python run_cluster.py
Enter k when prompted. For k = 2, the results go in results/tree_k2.

Pseudocode
    Ask for k
    Read tree.nwk and find the best split into k groups
    Write the gene assignments and cut edges under results
'''

from pathlib import Path

from src.input.gene_tree import read_newick
from src.tree_clustering.dp import solve


def main():
    tree_path = Path("tree.nwk")
    k = int(input("Number of clusters (k) = "))
    tree = read_newick(tree_path)
    part = solve(tree, k)

    # Create the output directory once clustering succeeds.
    output_dir = Path(f"results/tree_k{k}")
    output_dir.mkdir(parents=True, exist_ok=True)

    # Write one row per gene in the order it appears in the input tree.
    clusters_path = output_dir.joinpath("clusters.tsv")
    with open(clusters_path, "w", encoding="utf-8") as f:
        print("gene_id\tcluster_id", file=f)
        for gene in tree.gene_names:
            print(gene, part.labels[gene], sep="\t", file=f)

    # Each cut is the branch from a child node to its parent.
    cut_edges_path = output_dir.joinpath("cut_edges.tsv")
    with open(cut_edges_path, "w") as f:
        print("child_node\tparent_node\tlength", file=f)
        for child in part.cut_edges:
            print(child, tree.parent[child], tree.length[child], sep="\t", file=f)


if __name__ == "__main__":
    main()
    print("Clustering is done. See clusters.tsv and cut_edges.tsv in results/.")
