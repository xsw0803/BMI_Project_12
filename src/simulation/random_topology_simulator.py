#!/usr/bin/env python3
"""Sample species and ancestral-family topologies and evolve gene copies.

Writes nucleotide sequences, the true gene tree, and family labels for evaluation.

Run from the project root
    python src/simulation/random_topology_simulator.py --config extras/simulation_examples/config_random_easy.json --out data/simulated/easy

Pseudocode
    Read the simulation settings and optional ancestral sequence
    Sample the species tree and the ancestral family tree
    Simulate gene copies until one sample meets the filters
    Write the trees, sequences, reference labels and sample information
"""

import argparse
import json
import random
from pathlib import Path

from engine_core import (
    AttemptOverflow, Simulator, Species, evolve_sequence, label_tips,
    newick, prune,
)


EXAMPLE = {
    "k": 4,
    "species_count": 12,
    "species_root_age": 1.0,
    "family_age_min": 1.04,
    "family_age_max": 1.3,
    "late_duplication_rate": 0.35,
    "loss_rate": 0.02,
    "substitution_rate": 0.3,
    "branch_rate_multipliers": {"species": {}, "family": {}},
    "sequence_length": 600,
    "seed": 20261125,
    "replicates": 1,
    "require_all_species_families": True,
    "max_attempts": 200,
    "max_events_per_attempt": 100000,
    "stem_time": 0.2,
}


class FamilyBranch:
    def __init__(self, age, family=None, children=None):
        self.age = age
        self.family = family
        self.children = children


def check_config(cfg):
    for key in ("k", "species_count", "seed", "replicates", "max_attempts",
                "max_events_per_attempt"):
        if type(cfg.get(key)) is not int or (key != "seed" and cfg[key] <= 0):
            raise ValueError(f"{key} must be an integer (positive except seed)")
    if cfg["k"] < 2 or cfg["species_count"] < 2:
        raise ValueError("k and species_count must each be at least 2")
    for key in ("species_root_age", "family_age_min", "family_age_max",
                "late_duplication_rate", "loss_rate", "substitution_rate", "stem_time"):
        value = cfg.get(key)
        if type(value) not in (int, float) or not 0 <= value < float("inf"):
            raise ValueError(f"{key} must be a finite nonnegative number")
    if cfg["species_root_age"] <= 0 or cfg["substitution_rate"] <= 0:
        raise ValueError("species_root_age and substitution_rate must be positive")
    if not cfg["species_root_age"] < cfg["family_age_min"] < cfg["family_age_max"]:
        raise ValueError("family_age_min/max must be above species_root_age")
    if type(cfg.get("require_all_species_families")) is not bool:
        raise ValueError("require_all_species_families must be Boolean")
    if type(cfg.get("sequence_length")) is not int or cfg["sequence_length"] <= 0:
        raise ValueError("sequence_length must be a positive integer")
    multipliers = cfg.get("branch_rate_multipliers")
    if not isinstance(multipliers, dict) or set(multipliers) != {"species", "family"}:
        raise ValueError("branch_rate_multipliers needs species and family maps")
    species_names = set()
    for index in range(1, cfg["species_count"] + 1):
        species_names.add(f"S{index:02d}")
    family_names = set()
    for index in range(1, cfg["k"] + 1):
        family_names.add(f"F{index}")
    allowed = {"species": species_names, "family": family_names}
    for kind in ("species", "family"):
        mapping = multipliers[kind]
        if not isinstance(mapping, dict):
            raise ValueError(f"{kind} multipliers must be a map")
        for name, value in mapping.items():
            if name not in allowed[kind] or type(value) not in (int, float) or not 0 < value < float("inf"):
                raise ValueError(f"invalid {kind} multiplier: {name}={value}")


def random_species_tree(count, root_age, rng):
    pool = []
    for index in range(1, count + 1):
        pool.append(Species(f"S{index:02d}", age=0.0))
    ages = []
    for draw in range(count - 2):
        ages.append(rng.uniform(0.01 * root_age, 0.99 * root_age))
    ages.sort()
    ages.append(root_age)
    for number, age in enumerate(ages, 1):
        first, second = rng.sample(pool, 2)
        pool.remove(first)
        pool.remove(second)
        first.incoming_time = age - first.age
        second.incoming_time = age - second.age
        pool.append(Species(f"N{number:02d}", children=[first, second], age=age))
    return pool[0]


def species_newick(root):
    def render(node, is_root):
        text = node.name
        if node.children:
            branches = []
            for child in node.children:
                branches.append(render(child, False))
            text = "(" + ",".join(branches) + ")" + text
        if not is_root:
            text += f":{node.incoming_time:.12g}"
        return text
    return render(root, True) + ";\n"


def random_family_tree(k, minimum, maximum, rng):
    pool = []
    for index in range(1, k + 1):
        pool.append(FamilyBranch(0.0, f"F{index}"))
    ages = []
    for draw in range(k - 1):
        ages.append(rng.uniform(minimum, maximum))
    ages.sort()
    for age in ages:
        first, second = rng.sample(pool, 2)
        pool.remove(first)
        pool.remove(second)
        pool.append(FamilyBranch(age, children=(first, second)))
    return pool[0]


def family_newick(root):
    if root.family is not None:
        return root.family
    assert root.children is not None
    branches = []
    for child in root.children:
        branches.append(family_newick(child))
    return "(" + ",".join(branches) + ")"


def build_gene_tree(sim, family_tree, stem_time):
    root = sim.node(family_tree.age + stem_time, "origin", None)

    def descend(branch, parent):
        if branch.family is not None:
            sim.family_at_species_root(parent, branch.family)
            return
        node = sim.node(branch.age, "early_duplication", parent)
        assert branch.children is not None
        for child in branch.children:
            descend(child, node)

    descend(family_tree, root)
    result = prune(root)
    if result is None:
        raise RuntimeError("All lineages were lost")
    result.length = 0.0
    return result


def read_ancestor(cfg, config_path):
    if "ancestor_sequence" in cfg and "ancestor_fasta" in cfg:
        raise ValueError("Use only one of ancestor_sequence and ancestor_fasta")
    if "ancestor_fasta" in cfg:
        path = config_path.parent.joinpath(cfg["ancestor_fasta"]).resolve()
        records = []
        headers = []
        for index, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines()):
            line = line.strip()
            records.append(line)
            if line.startswith(">"):
                headers.append(index)
        if headers != [0]:
            raise ValueError("ancestor_fasta must contain exactly one FASTA record")
        sequence = "".join(records[1:]).upper()
    elif "ancestor_sequence" in cfg:
        sequence = str(cfg["ancestor_sequence"]).strip().upper()
    else:
        return None
    if not sequence:
        raise ValueError("Ancestor sequence must contain only A, C, G, T")
    for base in sequence:
        if base not in "ACGT":
            raise ValueError("Ancestor sequence must contain only A, C, G, T")
    return sequence


def sequences_from_ancestor(root, ancestor, rng):
    sequences = {}

    def visit(node, sequence):
        if node.label is not None:
            sequences[node.label] = sequence
        for child in node.children:
            child_sequence = evolve_sequence(sequence, child.length, rng)
            visit(child, child_sequence)

    visit(root, ancestor)
    return sequences


def save_one(cfg, folder, replicate_index, supplied_ancestor, sample_filter=None):
    rng = random.Random(cfg["seed"] + replicate_index)
    names = []
    for index in range(1, cfg["species_count"] + 1):
        names.append(f"S{index:02d}")
    families = set()
    for index in range(1, cfg["k"] + 1):
        families.add(f"F{index}")
    for attempt in range(1, cfg["max_attempts"] + 1):
        species = random_species_tree(cfg["species_count"], cfg["species_root_age"], rng)
        family_tree = random_family_tree(cfg["k"], cfg["family_age_min"],
                                         cfg["family_age_max"], rng)
        sim = Simulator(cfg, species, rng)
        try:
            root = build_gene_tree(sim, family_tree, cfg["stem_time"])
        except (AttemptOverflow, RuntimeError, RecursionError):
            continue
        leaves = label_tips(root)
        if cfg["require_all_species_families"]:
            observed = set()
            for leaf in leaves:
                observed.add((leaf.family, leaf.species))
            required = set()
            for family in families:
                for name in names:
                    required.add((family, name))
            accepted = required <= observed
        else:
            observed = set()
            for leaf in leaves:
                observed.add(leaf.family)
            accepted = families <= observed
        if not accepted or len(leaves) < 2:
            continue
        diagnostics = {}
        # Batch runs may need the sequences to decide whether to keep a sample.
        if sample_filter is not None:
            ancestor = supplied_ancestor or "".join(rng.choices("ACGT", k=cfg["sequence_length"]))
            sequences = sequences_from_ancestor(root, ancestor, rng)
            keep, diagnostics = sample_filter(root, leaves, sequences)
            if not keep:
                continue
        break
    else:
        raise ValueError("No valid sample within max_attempts")

    if sample_filter is None:
        ancestor = supplied_ancestor or "".join(rng.choices("ACGT", k=cfg["sequence_length"]))
        sequences = sequences_from_ancestor(root, ancestor, rng)
    folder.mkdir(parents=True, exist_ok=True)
    gene_tree_path = folder.joinpath("true_gene_tree.nwk")
    species_tree_path = folder.joinpath("sampled_species_tree.nwk")
    family_tree_path = folder.joinpath("sampled_family_topology.nwk")
    gene_tree_path.write_text(newick(root))
    species_tree_path.write_text(species_newick(species))
    family_tree_path.write_text(family_newick(family_tree) + ";\n")

    ancestor_path = folder.joinpath("ancestor.fasta")
    with open(ancestor_path, "w") as output:
        print(">ancestor", file=output)
        for start in range(0, len(ancestor), 80):
            print(ancestor[start:start + 80], file=output)

    sequences_path = folder.joinpath("sequences.fasta")
    with open(sequences_path, "w") as output:
        for leaf in leaves:
            seq = sequences[leaf.label]
            print(f">{leaf.label}", file=output)
            for start in range(0, len(seq), 80):
                print(seq[start:start + 80], file=output)

    labels_path = folder.joinpath("labels.tsv")
    with open(labels_path, "w") as output:
        print("leaf\tfamily\tspecies\tcopy", file=output)
        for leaf in leaves:
            copy = leaf.label.rsplit("copy", 1)[1]
            print(leaf.label, leaf.family, leaf.species, copy, sep="\t", file=output)

    events_path = folder.joinpath("events.jsonl")
    with open(events_path, "w") as output:
        for event in sim.events:
            print(json.dumps(event), file=output)
    counts = {}
    for leaf in leaves:
        counts[leaf.family] = counts.get(leaf.family, 0) + 1
    late_duplications = 0
    losses = 0
    family_split_ages = []
    for event in sim.events:
        if event["event"] == "late_duplication":
            late_duplications += 1
        elif event["event"] == "loss":
            losses += 1
        elif event["event"] == "early_duplication":
            family_split_ages.append(event["age"])
    family_split_ages.sort(reverse=True)
    ancestor_source = "random"
    if supplied_ancestor:
        ancestor_source = "provided"
    meta = {
        "replicate": replicate_index + 1,
        "seed": cfg["seed"] + replicate_index,
        "accepted_attempt": attempt,
        "family_count": cfg["k"],
        "leaf_count": len(leaves),
        "family_sizes": counts,
        "late_duplication_events": late_duplications,
        "loss_events": losses,
        "species_tree": species_newick(species).strip(),
        "family_topology": family_newick(family_tree) + ";",
        "family_split_ages": family_split_ages,
        "ancestor_sequence_source": ancestor_source,
        "sequence_length": len(ancestor),
        "config": cfg,
    }
    if sample_filter is not None:
        meta["distance_diagnostics"] = diagnostics
    metadata_path = folder.joinpath("metadata.json")
    metadata_path.write_text(json.dumps(meta) + "\n")
    return meta


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--write-example", type=Path)
    cli.add_argument("--config", type=Path)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    if args.write_example:
        args.write_example.write_text(json.dumps(EXAMPLE) + "\n")
        print(f"Wrote {args.write_example}")
        return
    if not args.config or not args.out:
        cli.error("provide --config and --out, or --write-example")
    cfg = json.loads(args.config.read_bytes())
    check_config(cfg)
    ancestor = read_ancestor(cfg, args.config)
    for index in range(cfg["replicates"]):
        folder = args.out
        if cfg["replicates"] > 1:
            folder = args.out.joinpath(f"rep_{index + 1:03d}")
        meta = save_one(cfg, folder, index, ancestor)
        print(f"{folder}: {meta['leaf_count']} leaves, {meta['family_count']} families, "
              f"{meta['late_duplication_events']} late duplications, "
              f"{meta['loss_events']} losses; attempt {meta['accepted_attempt']}")


if __name__ == "__main__":
    main()
