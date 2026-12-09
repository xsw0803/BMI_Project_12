'''
Run the clustering methods on all prepared simulation trees.

Run from the project root
    python -m src.benchmark.run_benchmark
Score tables go in results/benchmark/. q-DP partitions go in results/simulated_result/.

Pseudocode
    for split in development and test:
        for sample in manifest.tsv:
            read true_gene_tree.nwk and labels.tsv
            for method in the selected methods:
                time the clustering for the requested k
                if the method returns a partition:
                    compare predicted groups with reference families
                else:
                    record no_partition and leave the scores missing
                if this is the regular benchmark and q-DP found a partition:
                    write clusters.csv and cut_edges.csv for this tree
                add one result row for the tree and method
    group rows by split, experiment, condition, k and method
    report the success rate and median gene count across all runs
    report the median runtime and mean precision, recall and ARI from successful runs
    save CSV summaries for each difficulty and k
    for the regular benchmark, also save one overview row per method on the test set
    order the score reports from highest to lowest ARI
'''

import math
import os
from time import perf_counter

import pandas as pd

from src.benchmark.methods import METHODS
from src.benchmark.score import label_metrics
from src.input.gene_tree import parse_newick

METHOD_LABELS = {
    "q_dp_min2": "Our method (q-DP)",
    "q_dp_min1": "q-DP (min size 1)",
    "pd_dp_min2": "PD-DP",
    "longest_edges": "Longest edges",
    "ward_sqrt": "Ward",
    "treecluster_max": "TreeCluster",
    "upgma": "UPGMA",
}


def run_sample(tree_path, truth_path, sample, methods, partition_folder=None):
    # The prepared tree and label file use the same gene names.
    with open(tree_path) as file:
        newick = file.read().strip()

    tree = parse_newick(newick)
    gene_count = len(tree.genes)

    # The first two columns give the gene and its reference family.
    truth = {}
    with open(truth_path) as file:
        file.readline()  # Skip the header.
        for line in file:
            columns = line.strip().split("\t")
            gene = columns[0]
            family = columns[1]
            truth[gene] = family

    rows = []
    k = sample["k"]

    for method_name in methods:
        predict, min_size = methods[method_name]
        partition = None

        # DP returns a partition dictionary. The baselines return gene labels.
        started = perf_counter()
        if min_size is None:
            prediction = predict(newick, k)
        else:
            partition = predict(tree, k, min_size)
            prediction = None
            if partition is not None:
                prediction = partition["labels"]

        # Use milliseconds so short runs are visible at two decimal places.
        runtime_ms = (perf_counter() - started) * 1000

        # Keep a result row even when the method cannot return k groups.
        row = sample.copy()
        row.update({
            "method": METHOD_LABELS.get(method_name, method_name),
            "gene_count": gene_count,
            "status": "no_partition",
            "runtime_ms": runtime_ms,
            "pair_precision_pct": math.nan,
            "pair_recall_pct": math.nan,
            "ari": math.nan,
            "single_gene_cluster_count": math.nan,
        })

        # Score after timing so the runtime only covers clustering.
        if prediction is not None:
            scores = label_metrics(prediction, truth)
            if scores is None:
                row["status"] = "label_mismatch"
            else:
                row["status"] = "ok"
                row["pair_precision_pct"] = scores["pair_precision"] * 100
                row["pair_recall_pct"] = scores["pair_recall"] * 100
                row["ari"] = scores["ari"]
                row["single_gene_cluster_count"] = scores["single_gene_cluster_count"]

        # Save the q-DP partition when the caller supplies an output folder.
        if partition_folder is not None and method_name == "q_dp_min2" and partition is not None:
            write_partition(tree, partition, partition_folder)

        rows.append(row)

    return rows


def method_metrics(successful):
    # Average the scores across trees and use the median for runtime.
    return {
        "median_runtime_ms": successful["runtime_ms"].median(),
        "mean_pair_precision_pct": successful["pair_precision_pct"].mean(),
        "mean_pair_recall_pct": successful["pair_recall_pct"].mean(),
        "mean_ari": successful["ari"].mean(),
    }


def summarize_rows(results):
    # Compare repetitions of the same method under the same conditions.
    summaries = []
    group_columns = ["split", "experiment", "condition", "k", "method"]
    for (split, experiment, condition, k, method), group in results.groupby(group_columns):
        successful = group[group["status"] == "ok"]

        summary = {
            "split": split,
            "experiment": experiment,
            "condition": condition,
            "k": k,
            "method": method,
            "run_count": len(group),
            "success_rate": len(successful) / len(group),
            "median_gene_count": group["gene_count"].median(),
        }
        summary.update(method_metrics(successful))
        summary["mean_single_gene_cluster_count"] = successful["single_gene_cluster_count"].mean()
        summaries.append(summary)

    return pd.DataFrame(summaries)


def write_csv(table, path):
    # Score reports rank by ARI before rounding. Equal scores keep their order.
    for column in ("ari", "mean_ari", "ARI"):
        if column in table.columns:
            table = table.sort_values(column, ascending=False, kind="stable", na_position="last")
            break

    # Rewrite the same CSV each run. Keep two decimal places and show missing scores as NA.
    table.to_csv(path, index=False, float_format="%.2f", na_rep="NA")


def write_partition(tree, partition, folder):
    os.makedirs(folder, exist_ok=True)

    # Write one row per gene in the order it appears in the input tree.
    clusters = []
    for gene in tree.gene_names:
        clusters.append([gene, partition["labels"][gene]])

    cluster_table = pd.DataFrame(clusters, columns=["gene_id", "cluster_id"])
    write_csv(cluster_table, f"{folder}/clusters.csv")

    # Each cut is the branch from a child node to its parent.
    edges = []
    for child in partition["cut_edges"]:
        edges.append([child, tree.parent[child], tree.length[child]])

    edge_table = pd.DataFrame(edges, columns=["child_node", "parent_node", "length"])
    # Keep branch lengths at full precision, including very short branches.
    edge_table.to_csv(f"{folder}/cut_edges.csv", index=False)


def write_difficulty_tables(summary, output_folder):
    difficulty = summary[summary["experiment"] == "difficulty"]
    for (k, condition), group in difficulty.groupby(["k", "condition"]):
        folder = f"{output_folder}/k{k}"
        os.makedirs(folder, exist_ok=True)
        write_csv(group, f"{folder}/{condition}.csv")


def write_overview(results, path):
    # Compare methods on the test set before ranking them by mean ARI.
    test = results[results["split"] == "test"]
    rows = []
    for method, group in test.groupby("method", sort=False):
        successful = group[group["status"] == "ok"]
        row = {"method": method}
        row.update(method_metrics(successful))
        rows.append(row)

    columns = {
        "method": "Method",
        "median_runtime_ms": "Runtime (ms)",
        "mean_pair_precision_pct": "Precision (%)",
        "mean_pair_recall_pct": "Recall (%)",
        "mean_ari": "ARI",
    }
    overview = pd.DataFrame(rows, columns=list(columns))
    overview = overview.rename(columns=columns)
    write_csv(overview, path)


def main(methods=METHODS, data_folder="data/simulated",
         output_folder="results/benchmark", result_name="simulated_benchmark"):
    rows = []

    # Save partitions beside the benchmark folder during a regular run.
    partition_root = None
    if result_name == "simulated_benchmark":
        results_folder = os.path.dirname(os.path.normpath(output_folder))
        partition_root = os.path.join(results_folder, "simulated_result")

    # Folder names in a manifest are relative to its own dataset split.
    for split in ("development", "test"):
        split_folder = f"{data_folder}/{split}"
        manifest = f"{split_folder}/manifest.tsv"

        with open(manifest) as file:
            file.readline()  # Skip the header.

            for line in file:
                # The first four columns describe the sample. The last gives its folder.
                columns = line.strip().split("\t")
                experiment = columns[0]
                k = int(columns[1])
                condition = columns[2]
                replicate = int(columns[3])
                sample = {
                    "split": split,
                    "experiment": experiment,
                    "condition": condition,
                    "k": k,
                    "replicate": replicate,
                }

                folder = f"{split_folder}/{columns[-1]}"
                tree_path = f"{folder}/true_gene_tree.nwk"
                truth_path = f"{folder}/labels.tsv"

                # Include the split so matching replicate numbers have separate files.
                partition_folder = None
                if partition_root is not None:
                    sample_folder = f"k{k}/{experiment}/{condition}/{split}/rep_{replicate:03d}"
                    partition_folder = f"{partition_root}/{sample_folder}"

                rows.extend(run_sample(tree_path, truth_path, sample, methods, partition_folder))

    # Keep the detail, summary and difficulty reports together.
    report_folder = f"{output_folder}/{result_name}"
    os.makedirs(report_folder, exist_ok=True)
    result_path = f"{report_folder}/{result_name}.csv"
    summary_path = f"{report_folder}/{result_name}_summary.csv"

    results = pd.DataFrame(rows)
    summary = summarize_rows(results)
    write_csv(results, result_path)
    write_csv(summary, summary_path)
    write_difficulty_tables(summary, report_folder)

    if partition_root is not None:
        overview_path = f"{output_folder}/benchmark_overview.csv"
        write_overview(results, overview_path)
        print(f"Wrote q-DP partitions to {partition_root}.")

    print(f"Wrote {len(rows)} rows to {result_path}.")
    print(f"Wrote the summary to {summary_path}.")


if __name__ == "__main__":
    main()
