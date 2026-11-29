"""Read the case manifest (cases.tsv) defined in the 2026-11-22 handoff, section 3."""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

REQUIRED = ("case_id", "base_id", "split", "scenario", "tree_kind", "tree_path",
            "truth_path", "k")


@dataclass(frozen=True)
class Case:
    case_id: str
    base_id: str
    split: str
    scenario: str
    tree_kind: str
    tree_path: Path
    truth_path: Path
    k: int


def load_cases(manifest: str | Path) -> list[Case]:
    """Paths in the manifest are relative to its own directory."""
    manifest = Path(manifest)
    with open(manifest, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = set(REQUIRED) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{manifest}: missing columns {sorted(missing)}")
        cases = []
        for row in reader:
            k = int(row["k"])
            if k < 1:
                raise ValueError(f"{manifest}: k must be >= 1 for {row['case_id']}")
            cases.append(Case(row["case_id"], row["base_id"], row["split"], row["scenario"],
                              row["tree_kind"], manifest.parent / row["tree_path"],
                              manifest.parent / row["truth_path"], k))
    ids = [c.case_id for c in cases]
    if len(set(ids)) != len(ids):
        raise ValueError(f"{manifest}: duplicate case_id")
    return cases
