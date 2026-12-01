'''
Run the clustering methods on all prepared simulation trees.

Run from the project root
    python -m src.benchmark.run_benchmark
Results go in results/simulated_benchmark.tsv and its summary table.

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
                add one result row for the tree and method
    group rows by split, experiment, condition, k and method
    report the success rate and median gene count across all runs
    report the mean ARI, median runtime and mean single-gene group count from successful runs
    write the detailed results and summary tables
'''

import os
from statistics import mean, median
from time import perf_counter

from src.benchmark.methods import METHODS
from src.benchmark.score import label_metrics
from src.input.gene_tree import parse_newick


def run_sample(folder, sample, methods):
    # The prepared tree and label file use the same gene names.
    with open(f"{folder}/true_gene_tree.nwk") as file:
        newick = file.read().strip()

    tree = parse_newick(newick)
    gene_count = len(tree.genes)

    # The first two columns give the gene and its reference family.
    truth = {}
    with open(f"{folder}/labels.tsv") as file:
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

        # DP returns a partition dictionary. The baselines return gene labels.
        started = perf_counter()
        if min_size is None:
            prediction = predict(newick, k)
        else:
            partition = predict(tree, k, min_size)
            prediction = None
            if partition is not None:
                prediction = partition["labels"]

        runtime = perf_counter() - started

        # Keep a result row even when the method cannot return k groups.
        row = sample.copy()
        row.update({
            "method": method_name,
            "gene_count": gene_count,
            "status": "no_partition",
            "ari": "NA",
            "runtime_s": runtime,
            "pair_precision": "NA",
            "pair_recall": "NA",
            "single_gene_cluster_count": "NA",
        })

        # Score after timing so the runtime only covers clustering.
        if prediction is not None:
            row["status"] = "ok"
            row.update(label_metrics(prediction, truth))

        rows.append(row)

    return rows


def summarize_rows(rows):
    # Compare repetitions of the same method under the same conditions.
    groups = {}
    for row in rows:
        key = (row["split"], row["experiment"], row["condition"], row["k"], row["method"])
        if key not in groups:
            groups[key] = []
        groups[key].append(row)

    summaries = []
    for split, experiment, condition, k, method in sorted(groups):
        group = groups[(split, experiment, condition, k, method)]
        gene_counts = []
        scores = []
        runtimes = []
        single_gene_counts = []

        # Record tree sizes for all runs. Use successful runs for scores and time.
        for row in group:
            gene_counts.append(row["gene_count"])
            if row["status"] == "ok":
                scores.append(row["ari"])
                runtimes.append(row["runtime_s"])
                single_gene_counts.append(row["single_gene_cluster_count"])

        summary = {
            "split": split,
            "experiment": experiment,
            "condition": condition,
            "k": k,
            "method": method,
            "run_count": len(group),
            "success_rate": len(scores) / len(group),
            "median_gene_count": median(gene_counts),
            "mean_ari": "NA",
            "median_runtime_s": "NA",
            "mean_single_gene_cluster_count": "NA",
        }

        # Leave scores and time missing if every attempt failed.
        if scores:
            summary["mean_ari"] = mean(scores)
            summary["median_runtime_s"] = median(runtimes)
            summary["mean_single_gene_cluster_count"] = mean(single_gene_counts)

        summaries.append(summary)

    return summaries


def write_table(path, rows):
    # The rows all have the same keys. Use the first row for the header order.
    columns = list(rows[0])

    with open(path, "w") as file:
        print("\t".join(columns), file=file)

        for row in rows:
            values = []
            for column in columns:
                values.append(str(row[column]))

            print("\t".join(values), file=file)


def main(methods=METHODS, data_folder="data/simulated",
         output_folder="results", result_name="simulated_benchmark"):
    rows = []

    # Folder names in a manifest are relative to its own dataset split.
    for split in ("development", "test"):
        split_folder = f"{data_folder}/{split}"
        manifest = f"{split_folder}/manifest.tsv"

        with open(manifest) as file:
            file.readline()  # Skip the header.

            for line in file:
                # The first four columns describe the sample. The last gives its folder.
                columns = line.strip().split("\t")
                sample = {
                    "split": split,
                    "experiment": columns[0],
                    "condition": columns[2],
                    "k": int(columns[1]),
                    "replicate": int(columns[3]),
                }

                folder = f"{split_folder}/{columns[-1]}"
                rows.extend(run_sample(folder, sample, methods))

    # Both result files use the same output folder and name prefix.
    os.makedirs(output_folder, exist_ok=True)
    result_path = f"{output_folder}/{result_name}.tsv"
    summary_path = f"{output_folder}/{result_name}_summary.tsv"

    write_table(result_path, rows)
    write_table(summary_path, summarize_rows(rows))

    print(f"Wrote {len(rows)} rows to {result_path}.")
    print(f"Wrote the summary to {summary_path}.")


if __name__ == "__main__":
    main()
