"""Prepare the repository simulator's benchmark manifest for tree clustering."""
from __future__ import annotations

import argparse
import csv
import random
from dataclasses import replace
from pathlib import Path

from benchmark.cases import REQUIRED
from benchmark.evaluate import check_same_genes
from treecut.tree_io import read_newick, unrooted_newick


def import_cases(manifest: Path, out: Path, split: str, seed: int) -> Path:
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"experiment", "condition", "replicate", "folder", "k"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{manifest}: missing columns {sorted(missing)}")
        records = list(reader)
    if not records:
        raise ValueError(f"{manifest}: no cases")

    trees, labels, mappings = out / "trees", out / "truth", out / "leaf_ids"
    for directory in (trees, labels, mappings):
        directory.mkdir(parents=True, exist_ok=True)
    rows = []
    seen = set()
    for record in records:
        k = int(record["k"])
        experiment, condition = record["experiment"], record["condition"]
        case_id = f"{experiment}_k{k}_{condition}_r{int(record['replicate']):03d}"
        if not all(x and x.replace("_", "").replace("-", "").isalnum()
                   for x in (experiment, condition)):
            raise ValueError(f"invalid simulator scenario: {experiment!r}, {condition!r}")
        if case_id in seen:
            raise ValueError(f"duplicate simulator case {case_id}")
        seen.add(case_id)

        folder = manifest.parent / record["folder"]
        tree = read_newick(folder / "true_gene_tree.nwk")
        truth = {}
        with (folder / "labels.tsv").open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"leaf", "family"} <= set(reader.fieldnames or []):
                raise ValueError(f"{folder}: labels.tsv requires leaf and family")
            for row in reader:
                leaf, family = row["leaf"], row["family"]
                if not leaf or not family or leaf in truth:
                    raise ValueError(f"{folder}: missing or duplicate simulator label")
                truth[leaf] = family
        check_same_genes(dict.fromkeys(tree.gene_names), truth, str(folder))
        if len(set(truth.values())) != k:
            raise ValueError(f"{folder}: number of truth families differs from k")

        # Shuffle independently of family labels, input serialization, and manifest order.
        names = sorted(tree.gene_names)
        random.Random(f"{seed}:{case_id}").shuffle(names)
        new_ids = {gene: f"g{i:05d}" for i, gene in enumerate(names, 1)}
        anonymized = replace(tree, names=tuple(new_ids[name] if is_gene else name
                                               for name, is_gene in zip(tree.names, tree.is_gene)))
        newick, _ = unrooted_newick(anonymized)
        (trees / f"{case_id}.nwk").write_text(newick + "\n", encoding="utf-8")
        with (labels / f"{case_id}.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("gene_id", "family_id"))
            writer.writerows((new_ids[gene], truth[gene]) for gene in names)
        with (mappings / f"{case_id}.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("source_id", "gene_id"))
            writer.writerows(new_ids.items())
        rows.append((case_id, case_id, split, f"{experiment}_{condition}_k{k}", "simulated_true",
                     f"trees/{case_id}.nwk", f"truth/{case_id}.tsv", k))

    cases = out / "cases.tsv"
    with cases.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(REQUIRED)
        writer.writerows(rows)
    return cases


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--split", choices=("development", "test"), default="development")
    parser.add_argument("--id-seed", type=int, default=1, help="seed for assigning anonymous leaf IDs")
    args = parser.parse_args()
    print(f"wrote {import_cases(args.manifest, args.out, args.split, args.id_seed)}")


if __name__ == "__main__":
    main()
