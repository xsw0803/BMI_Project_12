'''
Cluster the prepared biological gene trees and compare the methods.

Run from the project root
    python -m src.benchmark.run_biological_validation

Pseudocode
    read the dataset names, target k, trees and reference labels from cases.tsv
    for each dataset:
        run and score the same methods as the simulation benchmark
        save our q-DP gene assignments and cut edges
    write one benchmark row per dataset and method
'''

import os

import pandas as pd

from src.benchmark.methods import METHODS
from src.benchmark.run_benchmark import run_sample, write_csv


def main(data_folder="data/biological_validation",
         output_folder="results/biological_validation"):
    cases_path = f"{data_folder}/cases.tsv"
    if not os.path.isfile(cases_path):
        print(f"No biological case list found at '{cases_path}'.")
        return

    rows = []
    with open(cases_path) as file:
        file.readline()  # Skip the header.

        for line in file:
            # The tree and label paths are relative to the case list.
            case_id, k, tree_name, truth_name = line.strip().split("\t")
            sample = {"dataset": case_id, "k": int(k)}
            tree_path = f"{data_folder}/{tree_name}"
            truth_path = f"{data_folder}/{truth_name}"
            if not os.path.isfile(tree_path) or not os.path.isfile(truth_path):
                print(f"Skipping {case_id} because its tree or reference labels are missing.")
                continue

            partition_folder = f"{output_folder}/{case_id}"
            rows.extend(run_sample(tree_path, truth_path, sample, METHODS, partition_folder))

    if not rows:
        return

    os.makedirs(output_folder, exist_ok=True)
    result_path = f"{output_folder}/biological_benchmark.csv"
    write_csv(pd.DataFrame(rows), result_path)
    print(f"Wrote {len(rows)} biological benchmark rows to {result_path}.")


if __name__ == "__main__":
    main()
