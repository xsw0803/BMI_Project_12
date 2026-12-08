"""Run the supplemental k=4 medium experiment with the integration pipeline."""

import argparse
import csv
import json
from importlib.metadata import version
from pathlib import Path
import platform
from textwrap import wrap
from unittest.mock import patch

import pandas as pd

from src.benchmark import run_benchmark
from src.simulation import run_simulation
from src.simulation.simulate_sample import save_one


LENGTHS = (500, 1000)
K = 4
CONDITION = "medium"
REPLICATES = 3
SEED_BASE = 20261208
UPSTREAM_COMMIT = "0d1ff8e560861ab5dea0efaa2c35099c7e9cb482"
SHARED_KEYS = (
    "species_count", "species_root_age", "loss_rate", "substitution_rate",
    "sequence_length", "require_all_species_families", "max_attempts",
    "max_events_per_attempt", "stem_time",
)


def save_one_with_fasta(config, folder, sequence_filter):
    accepted_sequences = {}

    def record_accepted(leaves, sequences, limits):
        diagnostics = sequence_filter(leaves, sequences, limits)
        if diagnostics is not None:
            accepted_sequences.update(sequences)
        return diagnostics

    metadata = save_one(config, folder, sequence_filter=record_accepted)
    if metadata is not None:
        label_rows = (folder / "labels.tsv").read_text(encoding="utf-8").splitlines()[1:]
        with (folder / "sequences.fasta").open("w", encoding="utf-8", newline="\n") as fasta:
            for row in label_rows:
                gene = row.split("\t")[0]
                fasta.write(f">{gene}\n")
                fasta.write("\n".join(wrap(accepted_sequences[gene], width=80)) + "\n")
    return metadata


def generate(output):
    upstream_config = Path(run_simulation.__file__).with_name("simulation_config.json")
    defaults = json.loads(upstream_config.read_text(encoding="utf-8"))
    manifest = []
    for length in LENGTHS:
        length_folder = Path("simulations") / f"{length}nt"
        destination = output / length_folder
        destination.mkdir(parents=True)
        settings = {
            **{key: defaults[key] for key in SHARED_KEYS},
            "sequence_length": length,
            "k_values": [K],
            "replicates_per_cell": REPLICATES,
            "seed_base": SEED_BASE,
            "late_duplication_rate": defaults["late_duplication_rate"],
            "min_duplicated_families_by_k": {str(K): defaults["min_duplicated_families_by_k"][str(K)]},
            "conditions": {CONDITION: defaults["conditions"][CONDITION]},
        }
        (destination / "benchmark_config_used.json").write_text(
            json.dumps(settings, indent=2) + "\n", encoding="utf-8"
        )
        base_config = {key: settings[key] for key in SHARED_KEYS}
        with patch.object(run_simulation, "save_one", new=save_one_with_fasta):
            samples = run_simulation.generate_condition(
                settings, base_config, destination, "difficulty", K, CONDITION
            )
        if len(samples) != REPLICATES:
            raise RuntimeError(f"Expected {REPLICATES} accepted samples at {length} nt, got {len(samples)}")
        for sample in samples:
            sample["sequence_length"] = length
            sample["folder"] = (length_folder / sample["folder"]).as_posix()
            manifest.append(sample)
        print(f"Generated {len(samples)} samples at {length} nt.", flush=True)

    with (output / "manifest.tsv").open("w", encoding="utf-8", newline="") as file:
        fields = ["experiment", "k", "condition", "sequence_length", "replicate", "folder"]
        writer = csv.DictWriter(file, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest)
    return manifest


def benchmark(output, manifest):
    rows = []
    for sample in manifest:
        folder = output / sample["folder"]
        parameters = {"split": "supplemental", **sample}
        rows.extend(run_benchmark.run_sample(
            folder / "true_gene_tree.nwk", folder / "labels.tsv",
            parameters, run_benchmark.METHODS,
        ))

    results = pd.DataFrame(rows)
    summaries = []
    for length, group in results.groupby("sequence_length"):
        summary = run_benchmark.summarize_rows(group)
        summary.insert(4, "sequence_length", length)
        summaries.append(summary)

    report = output / "benchmark"
    report.mkdir()
    run_benchmark.write_csv(results, report / "benchmark_runs.csv")
    run_benchmark.write_csv(pd.concat(summaries, ignore_index=True), report / "benchmark_summary.csv")
    print(f"Benchmarked {len(results)} tree-method runs.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="A new output directory")
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True)
    manifest = generate(output)
    benchmark(output, manifest)
    environment = {
        "upstream_commit": UPSTREAM_COMMIT,
        "python": platform.python_version(),
        **{package: version(package) for package in (
            "numpy", "scipy", "scikit-learn", "pandas", "treecluster", "treeswift", "niemads",
        )},
    }
    (output / "benchmark" / "environment.json").write_text(
        json.dumps(environment, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
