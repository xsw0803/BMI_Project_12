'''
Offer single-tree clustering, then ask whether to run the prepared benchmarks.

Run from the project root
    python run_cluster.py
Enter a Newick path and cluster count, or press Enter to skip the custom tree.
Enter y at the next prompt to run the simulated benchmark and biological validation.

Pseudocode
    ask for a Newick file path and skip custom clustering if it is blank
    if a tree is supplied:
        read k and ask again until the tree can be split into k groups
        create a new numbered output folder for this run
        write the gene assignments and cut edges, then print the output path
    ask whether to run the simulated benchmark and biological validation
    if the answer is yes:
        announce each stage, run it and save its results
'''

import os
import sys

from src.input.gene_tree import read_user_tree


def ask_for_tree():
    # A blank path skips custom clustering.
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


def cluster_user_tree():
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

    from src.benchmark.run_benchmark import write_partition

    user_results = "results/user_tree"
    os.makedirs(user_results, exist_ok=True)

    # Create the folder before writing so two runs cannot claim the same number.
    run_number = 1
    while True:
        output_dir = f"{user_results}/tree_k{k}_run_{run_number:03d}"
        try:
            os.mkdir(output_dir)
            break
        except FileExistsError:
            run_number += 1

    write_partition(tree, part, output_dir)
    print(f"Results written to {output_dir}.")


def main():
    cluster_user_tree()

    # The prepared datasets run only after the user opts in.
    print("Run the simulated benchmark and biological validation? (y/N): ", end="", flush=True)
    answer = sys.stdin.readline().strip().lower()
    if answer not in ("y", "yes"):
        return

    print("Running simulated benchmark...", flush=True)
    from src.benchmark.run_benchmark import main as run_benchmark

    run_benchmark()

    print("Running biological validation...", flush=True)
    from src.benchmark.run_biological_validation import main as run_biological_validation

    run_biological_validation()


if __name__ == "__main__":
    main()
