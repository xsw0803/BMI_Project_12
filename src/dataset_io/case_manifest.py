"""Read benchmark case manifests and reference labels.

Pseudocode
    Read each manifest row and resolve its paths next to the manifest
    Save the row as a Case with the tree, labels and number of groups
    Read each gene and its reference family into a dictionary
    Check that trees and labels refer to the same genes
"""
import csv
from pathlib import Path

REQUIRED = ("case_id", "base_id", "split", "scenario", "tree_kind", "tree_path",
            "truth_path", "k")
REFERENCE_COLUMNS = ("gene_id", "family_id")


class Case:
    def __init__(self, case_id, base_id, split, scenario, tree_kind,
                 tree_path, truth_path, k, label_columns=REFERENCE_COLUMNS):
        self.case_id = case_id
        self.base_id = base_id
        self.split = split
        self.scenario = scenario
        self.tree_kind = tree_kind
        self.tree_path = tree_path
        self.truth_path = truth_path
        self.k = k
        self.label_columns = label_columns


def load_cases(manifest):
    """Paths in the manifest are relative to its own directory."""
    manifest = Path(manifest)
    with open(manifest, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = set(REQUIRED) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{manifest}: missing columns {sorted(missing)}")
        cases = []
        for row in reader:
            k = int(row["k"])
            if k < 1:
                raise ValueError(f"{manifest}: k must be >= 1 for {row['case_id']}")
            tree_path = manifest.parent.joinpath(row["tree_path"])
            truth_path = manifest.parent.joinpath(row["truth_path"])
            case = Case(row["case_id"], row["base_id"], row["split"], row["scenario"],
                        row["tree_kind"], tree_path, truth_path, k)
            cases.append(case)
    case_ids = {case.case_id for case in cases}
    if len(case_ids) != len(cases):
        raise ValueError(f"{manifest}: duplicate case_id")
    return cases


def read_truth(path, columns=REFERENCE_COLUMNS):
    """Read an ID-to-family mapping from a reference label TSV."""
    gene_column, family_column = columns
    truth = {}
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not set(columns).issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: needs {gene_column}, {family_column} columns")
        for row in reader:
            gene, family = row[gene_column], row[family_column]
            if not gene or not family:
                raise ValueError(f"{path}:{reader.line_num}: empty {gene_column} or {family_column}")
            if gene in truth:
                raise ValueError(f"{path}:{reader.line_num}: duplicate {gene_column} {gene}")
            truth[gene] = family
    return truth


def check_same_genes(pred, truth, what="prediction"):
    predicted, reference = set(pred), set(truth)
    missing, extra = reference - predicted, predicted - reference
    if missing or extra:
        raise ValueError(f"{what} and truth differ: missing {sorted(missing)[:5]}, "
                         f"extra {sorted(extra)[:5]}")
