"""List the benchmark methods and their settings.

Pseudocode
    Link each method ID to its clustering function
    For a DP method, save its objective and minimum cluster size
    Validate the requested method IDs
    Run a method with the Newick tree and k
"""
from argparse import ArgumentTypeError

from src.baselines.tree_baselines import KUnattainable, longest_edges, treecluster_max, upgma, ward_sqrt
from src.dataset_io.tree_io import parse_newick
from src.tree_clustering.dp import NoLegalPartition, solve


class MethodFailure(RuntimeError):
    def __init__(self, status, message=""):
        super().__init__(message)
        self.status = status


class MethodSpec:
    def __init__(self, name, predict, objective=None, min_size=None):
        self.name = name
        self.predict = predict
        self.objective = objective  # used for DP diagnostics
        self.min_size = min_size


def _dp_method(objective, min_size, *, primary=False):
    """Use the same settings for prediction, the display name and DP diagnostics."""
    def predict(newick, k):
        tree = parse_newick(newick)
        part = solve(tree, k, objective, min_size)
        return part.labels

    objective_name = "PD" if objective == "pd" else objective
    name = f"{objective_name}-DP, min size {min_size}"
    if primary:
        name += " (main)"
    return MethodSpec(name, predict, objective, min_size)


METHODS = {
    "M1": _dp_method("q", 2, primary=True),
    "B1": MethodSpec("longest edges", longest_edges),
    "B2": MethodSpec("Ward on sqrt(d)", ward_sqrt),
    "B3": MethodSpec("TreeCluster max", treecluster_max),
    "B4": MethodSpec("UPGMA", upgma),
    "M2": _dp_method("pd", 2),
    "A1": _dp_method("q", 1),
}


def _parse_method_ids(value):
    method_ids = [method.strip() for method in value.split(",")]
    unique_ids = set(method_ids)
    unknown = unique_ids - METHODS.keys()
    if unknown:
        raise ArgumentTypeError(f"unknown methods {sorted(unknown)}; choose from {list(METHODS)}")
    if len(unique_ids) != len(method_ids):
        raise ArgumentTypeError("method IDs must be unique")
    return method_ids


def add_methods_argument(parser):
    parser.add_argument(
        "--methods", type=_parse_method_ids, default=list(METHODS), metavar="ID[,ID...]",
        help=f"comma-separated method IDs, default: {','.join(METHODS)}",
    )


def run_method(method_id, newick, k):
    """Run one method; known failure modes become MethodFailure with a status code."""
    try:
        return METHODS[method_id].predict(newick, k)
    except NoLegalPartition as exc:
        raise MethodFailure("NO_LEGAL_PARTITION", str(exc)) from exc
    except KUnattainable as exc:
        raise MethodFailure("K_UNATTAINABLE", str(exc)) from exc
