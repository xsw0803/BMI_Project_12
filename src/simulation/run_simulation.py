#!/usr/bin/env python3
'''
Generate raw trees for the benchmark's difficulty and size experiments.

Run from the project root
    python -m src.simulation.run_simulation
Set output_folder in simulation_config.json to a new directory before running.

Pseudocode
    read all settings from simulation_config.json
    create the output directory and save a copy of the settings
    for experiment in difficulty and size:
        for each k and condition:
            combine the shared settings with this condition
            for each replicate:
                set its starting seed and output path
                try to save one sample using the sequence distance filter
                if a sample was saved:
                    add its condition, k, replicate number and path to the manifest
    write manifest.tsv for both experiment series

    function check_sequence_distances(leaves, sequences, limits):
        for each pair of genes:
            measure the fraction of positions with different bases
            put the distance in the within-family or between-family list
        if either list is empty:
            reject the sample
        margin <- between-family 10th percentile - within-family 90th percentile
        overlap <- fraction of between-family distances at or below that 90th percentile
        return the distance summary if both measures fall within the limits
'''

import json
import math
from pathlib import Path

import numpy as np

from src.simulation.simulate_sample import save_one


def check_sequence_distances(leaves, sequences, limits):
    # Convert each sequence once so matching positions can be compared together.
    bases_by_gene = {}
    for leaf in leaves:
        name = leaf["name"]
        bases = list(sequences[name])
        bases_by_gene[name] = np.array(bases)

    # Count each pair once and keep the within- and between-family lists separate.
    within = []
    between = []

    for index, first in enumerate(leaves):
        left = bases_by_gene[first["name"]]
        for second in leaves[index + 1:]:
            right = bases_by_gene[second["name"]]
            differences = np.count_nonzero(left != right)
            distance = differences / len(left)

            if first["family"] == second["family"]:
                within.append(distance)
            else:
                between.append(distance)

    if not within or not between:
        return

    # Compare the high within-family distances with the low between-family distances.
    within_q90 = float(np.quantile(within, 0.9))
    between_q10 = float(np.quantile(between, 0.1))

    overlapping_pairs = 0
    for distance in between:
        if distance <= within_q90:
            overlapping_pairs += 1

    overlap = round(overlapping_pairs / len(between), 6)
    margin = round(between_q10 - within_q90, 8)

    # Conditions with no bounds use the full range.
    minimum_overlap = limits.get("overlap_fraction_min", 0)
    maximum_overlap = limits.get("overlap_fraction_max", 1)
    minimum_margin = limits.get("distance_margin_min", -math.inf)
    maximum_margin = limits.get("distance_margin_max", math.inf)
    overlap_ok = minimum_overlap <= overlap <= maximum_overlap
    margin_ok = minimum_margin <= margin <= maximum_margin

    if overlap_ok and margin_ok:
        return {
            "sequence_margin": margin,
            "sequence_overlap_fraction": overlap,
        }


def generate_condition(settings, base_config, output, experiment, k, level):
    # Difficulty varies sequence separation. Size varies the duplication rate.
    if experiment == "difficulty":
        condition = settings["conditions"][level]
        rate = settings["late_duplication_rate"]
        seed_offset = 0
        minimum_families = settings["min_duplicated_families_by_k"][str(k)]
    else:
        condition = settings["size_experiment"]
        rate = condition["late_duplication_rates"][level]
        seed_offset = 1000000
        minimum_families = 0

    # Pair the starting seeds across conditions for the same k and replicate.
    first_seed = settings["seed_base"] + 10000 * k + seed_offset

    # Pass the shared settings and the current condition to the simulator.
    config = base_config.copy()
    config.update({
        "k": k,
        "family_age_min": condition["family_age_min"],
        "family_age_max": condition["family_age_max"],
        "late_duplication_rate": rate,
        "min_duplicated_families": minimum_families,
        "branch_rate_multipliers": {
            "species": condition["species_rate_multipliers"],
            "family": {},
        },
        "sequence_limits": condition,
    })

    rows = []
    replicates = settings["replicates_per_cell"]

    for replicate in range(1, replicates + 1):
        config["seed"] = first_seed + replicate - 1
        relative_folder = f"{experiment}/k{k}/{level}/rep_{replicate:03d}"
        folder = output.joinpath(relative_folder)
        metadata = save_one(config, folder, sequence_filter=check_sequence_distances)

        # The benchmark manifest lists only samples that were written.
        if metadata is not None:
            rows.append({
                "experiment": experiment,
                "k": k,
                "condition": level,
                "replicate": replicate,
                "folder": relative_folder,
            })

    return rows


def main():
    config_path = "src/simulation/simulation_config.json"
    with open(config_path) as file:
        settings = json.load(file)

    output = Path(settings["output_folder"])

    # Use a new folder so a run cannot overwrite a previous batch.
    if output.exists():
        print(f"Output directory already exists: {output}")
        return
    output.mkdir(parents=True)

    used_config_path = output.joinpath("benchmark_config_used.json")
    used_config_path.write_text(json.dumps(settings) + "\n")

    # Both experiments use the same species, sequence and sampling settings.
    shared_keys = (
        "species_count", "species_root_age", "loss_rate", "substitution_rate",
        "sequence_length", "require_all_species_families", "max_attempts",
        "max_events_per_attempt", "stem_time",
    )
    base_config = {}
    for key in shared_keys:
        base_config[key] = settings[key]

    # Generate the difficulty series first, followed by the size series.
    rows = []
    for k in settings["k_values"]:
        for level in settings["conditions"]:
            rows.extend(generate_condition(settings, base_config, output,
                                           "difficulty", k, level))

    size = settings["size_experiment"]
    for k in size["k_values"]:
        for level in size["late_duplication_rates"]:
            rows.extend(generate_condition(settings, base_config, output,
                                           "size", k, level))

    manifest_path = output.joinpath("manifest.tsv")
    with open(manifest_path, "w") as file:
        print("experiment\tk\tcondition\treplicate\tfolder", file=file)

        for row in rows:
            print(row["experiment"], row["k"], row["condition"],
                  row["replicate"], row["folder"], sep="\t", file=file)

    print(f"Finished {len(rows)} trees in {output}")


if __name__ == "__main__":
    main()
