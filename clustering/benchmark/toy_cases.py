"""TOY case generator for testing the benchmark pipeline only.

This is NOT the project simulator (owned by the data group) and its numbers are not
project results. It writes cases.tsv, trees/ and truth/ in the handoff format, with
scenario names following the convention in hypotheses.json.

Model (time units, species-tree height 1): random coalescent-shaped species tree; k-1
family-defining duplications at times 1+g+U(0,1) on random lineages; every family
inherits the species tree; branch length = time * MU * family rate LogNormal(0, sigma_fam)
* branch rate LogNormal(0, sigma_br); each tip lost with probability p_loss (at least two
tips kept per family). Gene IDs are anonymous and shuffled.

Usage: python -m benchmark.toy_cases --out toy_run --reps 5
"""
from __future__ import annotations

import argparse
import math
import random
from pathlib import Path

MU = 0.5
BASE = {"g": 0.3, "k": 4, "S": 12, "sigma_fam": 0.3, "sigma_br": 0.3, "p_loss": 0.1}
SWEEPS = {"g": [0.02, 0.05, 0.1, 0.6], "k": [2, 6, 8], "S": [6, 24],
          "sigma_fam": [0.0, 0.6], "sigma_br": [0.0, 0.6], "p_loss": [0.0, 0.3]}


def _species_tree(rng: random.Random, n_species: int) -> dict:
    lineages = [{"time": 0.0, "children": [], "sp": s} for s in range(n_species)]
    t = 0.0
    while len(lineages) > 1:
        n = len(lineages)
        t += rng.expovariate(n * (n - 1) / 2)
        i, j = sorted(rng.sample(range(n), 2))
        b, a = lineages.pop(j), lineages.pop(i)
        lineages.append({"time": t, "children": [a, b]})
    root = lineages[0]
    if root["time"] > 0:
        _scale(root, 1.0 / root["time"])
    return root


def _scale(node: dict, f: float) -> None:
    node["time"] *= f
    for c in node["children"]:
        _scale(c, f)


def _copy_family(node: dict, fam: int) -> dict:
    return {"time": node["time"], "fam": fam, "sp": node.get("sp"),
            "children": [_copy_family(c, fam) for c in node["children"]]}


def make_tree(rng: random.Random, g: float, k: int, S: int, sigma_fam: float,
              sigma_br: float, p_loss: float) -> tuple[str, dict[str, str]]:
    species = _species_tree(rng, S)
    lineages = [_copy_family(species, f) for f in range(k)]
    for t in sorted(1 + g + rng.random() for _ in range(k - 1)):
        i, j = sorted(rng.sample(range(len(lineages)), 2))
        b, a = lineages.pop(j), lineages.pop(i)
        lineages.append({"time": t, "fam": None, "children": [a, b]})
    root = lineages[0]
    fam_rate = [math.exp(rng.gauss(0, sigma_fam)) for _ in range(k)]

    tips: list[dict] = []
    stack = [(root, None)]
    while stack:  # assign branch lengths
        node, parent = stack.pop()
        if parent is None:
            node["len"] = 0.0
        else:
            rate = fam_rate[node["fam"]] if node["fam"] is not None else 1.0
            node["len"] = ((parent["time"] - node["time"]) * MU * rate
                           * math.exp(rng.gauss(0, sigma_br)))
        if not node["children"]:
            tips.append(node)
        stack.extend((c, node) for c in node["children"])
    for f in range(k):  # gene loss, keeping >= 2 tips per family
        fam_tips = [t for t in tips if t["fam"] == f]
        while True:
            for t in fam_tips:
                t["alive"] = rng.random() >= p_loss
            if sum(t["alive"] for t in fam_tips) >= 2:
                break
    order = list(range(len(tips)))
    rng.shuffle(order)
    truth = {}
    for idx, t in zip(order, tips):
        t["name"] = f"g{idx:04d}"
        if t["alive"]:
            truth[t["name"]] = f"F{t['fam'] + 1}"
    text, _ = _newick(root)
    return text + ";", truth


def _newick(node: dict) -> tuple[str, float] | None:
    """(text without own length, own length); unary nodes left by loss are suppressed."""
    if not node["children"]:
        return (node["name"], node["len"]) if node["alive"] else None
    parts = [p for p in (_newick(c) for c in node["children"]) if p]
    if not parts:
        return None
    if len(parts) == 1:
        return parts[0][0], parts[0][1] + node["len"]
    return "(" + ",".join(f"{t}:{ln!r}" for t, ln in parts) + ")", node["len"]


def scenarios() -> list[tuple[str, dict]]:
    out = [("base", dict(BASE))]
    for factor, levels in SWEEPS.items():
        out += [(f"{factor}={lv}", {**BASE, factor: lv}) for lv in levels]
    return out


def write_cases(out: str | Path, reps: int, seed: int = 1, only: list[str] | None = None) -> Path:
    out = Path(out)
    (out / "trees").mkdir(parents=True, exist_ok=True)
    (out / "truth").mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    lines = ["case_id\tbase_id\tsplit\tscenario\ttree_kind\ttree_path\ttruth_path\tk"]
    for name, p in scenarios():
        if only and name not in only:
            continue
        for r in range(reps):
            case = f"toy_{name.replace('=', '')}_r{r:02d}"
            nwk, truth = make_tree(rng, **p)
            (out / "trees" / f"{case}.nwk").write_text(nwk + "\n", encoding="utf-8")
            (out / "truth" / f"{case}.tsv").write_text(
                "gene_id\tfamily_id\n" + "".join(f"{g}\t{f}\n" for g, f in sorted(truth.items())),
                encoding="utf-8")
            lines.append(f"{case}\t{case}\ttoy\t{name}\tsimulated_true\ttrees/{case}.nwk\t"
                         f"truth/{case}.tsv\t{p['k']}")
    manifest = out / "cases.tsv"
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return manifest


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="TOY cases for pipeline testing only")
    ap.add_argument("--out", required=True)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args(argv)
    print(f"wrote {write_cases(args.out, args.reps, args.seed)}")


if __name__ == "__main__":
    main()
