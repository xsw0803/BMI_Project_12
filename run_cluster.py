'''
Run the simulation benchmark and biological validation, then offer single-tree clustering.

Run from the project root
    python run_cluster.py
After the prepared datasets finish, enter a Newick path and cluster count.
Press Enter at the file prompt to finish with the prepared results.

Pseudocode
    announce the simulated benchmark
    run the benchmark and save our partitions on the simulated trees
    announce biological validation
    run biological validation and save our partitions on the real trees
    repeat until a valid tree is supplied:
        read a file path
        if the path is blank or input ends:
            finish with the prepared results
        read the tree and print a message if the file or tree is invalid
    repeat until a valid split is found:
        read k and check that it is a whole number in the allowed range
        if the tree cannot be split into k groups:
            print a message and ask for k again
    write the gene assignments and cut edges as CSV files
'''

import os
import sys

from src.input.gene_tree import read_user_tree


def ask_for_tree():
    # A blank path finishes the run after the prepared datasets.
    while True:
        print("Your newick file path (Enter to skip): ", end="", flush=True)
        path = sys.stdin.readline().strip().strip("\"'")
        if not path:
            return

        # The tree reader prints the reason when the file cannot be used.
        tree = read_user_tree(os.path.expanduser(path))
        if tree is not None:
            return tree


def ask_for_k(max_k):
    while True:
        print("Number of clusters (k): ", end="", flush=True)
        line = sys.stdin.readline()

        # The end of input is different from an entered blank line.
        if line == "":
            print("No cluster count was provided. Single-tree clustering skipped.")
            return

        # Check the digits before converting the answer to an integer.
        digits = line.strip().removeprefix("+")
        if not digits.isdecimal():
            print(f"Enter k as a whole number from 1 to {max_k}.")
            continue

        # A value with more digits than the limit is already too large.
        digits = digits.lstrip("0") or "0"
        if len(digits) <= len(str(max_k)):
            k = int(digits)
            if 1 <= k <= max_k:
                return k

        print(f"Choose k from 1 to {max_k} so each cluster can have at least two genes.")


def main():
    # Print the first progress message before loading the scientific libraries.
    print("Running simulated benchmark...", flush=True)
    from src.benchmark.run_benchmark import main as run_benchmark, write_partition

    run_benchmark()

    print("Running biological validation...", flush=True)
    from src.benchmark.run_biological_validation import main as run_biological_validation

    run_biological_validation()

    tree = ask_for_tree()
    if tree is None:
        return

    from src.tree_clustering.dp import solve

    # Each group needs at least two genes. Some trees also limit which cuts are possible.
    max_k = len(tree.genes) // 2
    while True:
        k = ask_for_k(max_k)
        if k is None:
            return

        part = solve(tree, k)
        if part is not None:
            break

        print(f"Cannot cut this tree into {k} groups of at least two genes. Try a smaller k.")

    output_dir = f"results/user_tree/tree_k{k}"
    write_partition(tree, part, output_dir)
    print(f"Results written to {output_dir}.")


if __name__ == "__main__":
    main()
