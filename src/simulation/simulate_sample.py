'''
Find and save one simulated sample that meets the experiment rules.

Pseudocode
    set the random seed and list the required families or family-species pairs
    repeat up to the configured number of attempts:
        build a candidate gene tree
        if there is no surviving tree:
            try the next candidate
        label each surviving gene by family, species and copy number
        if fewer than two genes survive or a tree requirement fails:
            try the next candidate
        if a sequence filter is supplied:
            draw an ancestor sequence and evolve it along the branches
            if the leaf sequences fail the distance filter:
                try the next candidate
        write the Newick tree, the reference labels and the sample metadata
        return the sample metadata
    return no sample if every attempt fails
'''

import json
import math
import random

from src.input.gene_tree import write_newick
from src.simulation.build_gene_tree import build_gene_tree, sample_topologies


def label_leaves(root):
    leaves = []
    counts = {}
    duplicated_families = set()
    pending = [root]

    while pending:
        node = pending.pop()

        if node["children"]:
            # Count a family once, even if several late duplications survived.
            if node["event"] == "late_duplication":
                duplicated_families.add(node["family"])

            pending.append(node["children"][1])
            pending.append(node["children"][0])
        else:
            # Copy numbers distinguish genes from the same family and species.
            family = node["family"]
            species = node["species"]
            key = (family, species)
            counts[key] = counts.get(key, 0) + 1
            node["name"] = f"{family}__{species}__copy{counts[key]}"
            leaves.append(node)

    return leaves, len(duplicated_families)


def evolve_sequence(sequence, length, rng):
    # JC69 gives the probability of a substitution over this branch length.
    probability_change = -0.75 * math.expm1(-4.0 * length / 3.0)
    alphabet = "ACGT"
    result = []

    for base in sequence:
        if rng.random() < probability_change:
            # Choose uniformly from the other three bases.
            new_index = (alphabet.index(base) + rng.randrange(1, 4)) % 4
            result.append(alphabet[new_index])
        else:
            result.append(base)

    return "".join(result)


def sequences_from_ancestor(root, ancestor, rng):
    sequences = {}
    pending = [(root, ancestor)]

    while pending:
        node, parent_sequence = pending.pop()

        # The root starts with the ancestor sequence and has no incoming branch.
        sequence = parent_sequence
        if node is not root:
            sequence = evolve_sequence(parent_sequence, node["length"], rng)

        if node["children"]:
            pending.append((node["children"][1], sequence))
            pending.append((node["children"][0], sequence))
        else:
            # The distance filter uses the sequences at the leaves.
            sequences[node["name"]] = sequence

    return sequences


def save_one(cfg, folder, sequence_filter=None):
    rng = random.Random(cfg["seed"])
    species_names = []
    for index in range(1, cfg["species_count"] + 1):
        species_names.append(f"S{index:02d}")

    family_names = []
    for index in range(1, cfg["k"] + 1):
        family_names.append(f"F{index}")

    # Check coverage either by family alone or by family and species together.
    require_all_species = cfg["require_all_species_families"]
    minimum_families = cfg.get("min_duplicated_families", 0)
    required = set()

    for family in family_names:
        if require_all_species:
            for species in species_names:
                required.add((family, species))
        else:
            required.add(family)

    accepted = False
    for attempt in range(1, cfg["max_attempts"] + 1):
        species, families = sample_topologies(cfg, species_names, family_names, rng)

        # A new candidate starts with fresh event counts.
        state = {
            "config": cfg,
            "rng": rng,
            "node_count": 0,
            "event_limit": cfg["max_events_per_attempt"],
            "late_duplications": 0,
            "losses": 0,
        }

        root = build_gene_tree(state, species, families)
        if root is None:
            continue

        # Check the tree before evolving any sequences.
        leaves, duplicated_families = label_leaves(root)
        if len(leaves) < 2 or duplicated_families < minimum_families:
            continue

        observed = set()
        for leaf in leaves:
            if require_all_species:
                observed.add((leaf["family"], leaf["species"]))
            else:
                observed.add(leaf["family"])

        if not required <= observed:
            continue

        # Sequence filtering is optional and uses only in-memory sequences.
        diagnostics = None
        if sequence_filter is not None:
            ancestor = "".join(rng.choices("ACGT", k=cfg["sequence_length"]))
            sequences = sequences_from_ancestor(root, ancestor, rng)
            diagnostics = sequence_filter(leaves, sequences, cfg["sequence_limits"])
            if diagnostics is None:
                continue

        accepted = True
        break

    if not accepted:
        return

    # The benchmark reads the Newick tree and reference labels.
    folder.mkdir(parents=True, exist_ok=True)

    write_newick(root, folder.joinpath("true_gene_tree.nwk"))

    with open(folder.joinpath("labels.tsv"), "w") as file:
        print("leaf\tfamily", file=file)
        for leaf in leaves:
            print(leaf["name"], leaf["family"], sep="\t", file=file)

    # Record the seed, accepted attempt, and size of the saved sample.
    metadata = {
        "seed": cfg["seed"],
        "accepted_attempt": attempt,
        "family_count": cfg["k"],
        "leaf_count": len(leaves),
        "late_duplication_events": state["late_duplications"],
        "duplicated_families": duplicated_families,
        "loss_events": state["losses"],
    }

    if diagnostics is not None:
        metadata["distance_diagnostics"] = diagnostics

    metadata_path = folder.joinpath("metadata.json")
    metadata_path.write_text(json.dumps(metadata) + "\n")

    return metadata
