"""Method registry. Every predictor sees only the presented Newick string and k."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from benchmark.baselines import (KUnattainable, longest_edges, treecluster_max, upgma,
                                 ward_sqrt)
from treecut.dp import NoLegalPartition, solve
from treecut.tree_io import parse_newick


class MethodFailure(RuntimeError):
    def __init__(self, status: str, message: str = "") -> None:
        super().__init__(message)
        self.status = status


@dataclass(frozen=True)
class MethodSpec:
    name: str
    predict: Callable[[str, int], dict[str, int]]
    objective: str | None = None  # set for DP methods (used for error attribution)
    min_size: int | None = None


def _dp(objective: str, min_size: int) -> Callable[[str, int], dict[str, int]]:
    def predict(newick: str, k: int) -> dict[str, int]:
        return solve(parse_newick(newick), k, objective, min_size).labels
    return predict


METHODS: dict[str, MethodSpec] = {
    "M1": MethodSpec("q-DP, min size 2 (main)", _dp("q", 2), "q", 2),
    "B1": MethodSpec("longest edges", longest_edges),
    "B2": MethodSpec("Ward on sqrt(d)", ward_sqrt),
    "B3": MethodSpec("TreeCluster max", treecluster_max),
    "B4": MethodSpec("UPGMA", upgma),
    "M2": MethodSpec("PD-DP, min size 2", _dp("pd", 2), "pd", 2),
    "A1": MethodSpec("q-DP, min size 1", _dp("q", 1), "q", 1),
}
MAIN_TABLE = ("M1", "B1", "B2", "B3", "B4")
ABLATION_TABLE = ("M1", "M2", "A1")


def run_method(method_id: str, newick: str, k: int) -> dict[str, int]:
    """Run one method; known failure modes become MethodFailure with a status code."""
    try:
        return METHODS[method_id].predict(newick, k)
    except NoLegalPartition as exc:
        raise MethodFailure("NO_LEGAL_PARTITION", str(exc)) from exc
    except KUnattainable as exc:
        raise MethodFailure("K_UNATTAINABLE", str(exc)) from exc
