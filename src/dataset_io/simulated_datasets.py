"""Describe simulated trees using the common benchmark case format.

Pseudocode
    Read a sample folder or each folder named in the simulation manifest
    Get the number of families from metadata.json
    Choose the true tree or a supplied inferred tree
    Build a Case that points to the tree and labels.tsv
"""

import csv
import json
from pathlib import Path

from src.dataset_io.case_manifest import Case, load_cases


def load_simulated_case(directory, *, dataset_id=None, tree_path=None, split="development"):
    """Describe one replicate, optionally using a reconstructed Newick tree."""
    metadata_path = directory.joinpath("metadata.json")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if not isinstance(metadata, dict):
        raise ValueError(f"{metadata_path}: expected a JSON object")
    k = metadata.get("family_count")
    if type(k) is not int or k < 1:
        raise ValueError(f"{metadata_path}: expected a positive integer family_count")

    base_id = dataset_id or directory.name
    if tree_path is None:
        case_id = base_id
        tree_kind = "simulated_true"
    else:
        case_id = f"{base_id}/inferred"
        tree_kind = "simulated_inferred"

    return Case(
        case_id=case_id,
        base_id=base_id,
        split=split,
        scenario=base_id.rpartition("/")[0] or "simulated",
        tree_kind=tree_kind,
        tree_path=tree_path or directory.joinpath("true_gene_tree.nwk"),
        truth_path=directory.joinpath("labels.tsv"),
        k=k,
        label_columns=("leaf", "family"),
    )


def iter_simulated_cases(manifest, *, split="development"):
    """Read benchmark replicates in manifest order using their relative paths as IDs."""
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if "folder" not in (rows.fieldnames or ()):
            raise ValueError(f"{manifest}: expected a folder column")
        seen = set()
        for row in rows:
            folder = row["folder"]
            if not folder:
                raise ValueError(f"{manifest}:{rows.line_num}: missing replicate folder")
            if folder in seen:
                raise ValueError(f"{manifest}:{rows.line_num}: duplicate replicate folder {folder}")
            seen.add(folder)
            sample_dir = manifest.parent.joinpath(folder)
            case = load_simulated_case(sample_dir, dataset_id=folder, split=split)
            reported_k = row.get("k")
            if reported_k and int(reported_k) != case.k:
                raise ValueError(f"{manifest}:{rows.line_num}: k differs from metadata for {folder}")
            experiment, condition = row.get("experiment"), row.get("condition")
            if experiment and condition:
                case.scenario = f"{experiment}/k{case.k}/{condition}"
            yield case


def add_case_arguments(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--cases", type=Path, help="case manifest with explicit tree and truth paths")
    source.add_argument("--simulated", type=Path, help="one simulator replicate directory")
    source.add_argument("--manifest", type=Path, help="simulator batch manifest.tsv")
    parser.add_argument("--tree", type=Path, help="inferred Newick tree to use with --simulated")
    parser.add_argument("--split", choices=("development", "test"), help="split for simulator cases (default: development)")


def cases_from_args(parser, args):
    if args.tree is not None and args.simulated is None:
        parser.error("--tree requires --simulated")
    if args.cases is not None:
        if args.split is not None:
            parser.error("--split is set in the manifest with --cases")
        return load_cases(args.cases)
    split = args.split or "development"
    if args.manifest is not None:
        return iter_simulated_cases(args.manifest, split=split)
    return [load_simulated_case(args.simulated, tree_path=args.tree, split=split)]
