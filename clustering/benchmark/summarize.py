"""Summarise results.tsv: per-scenario tables, paired differences, DP diagnostics and the
pre-registered hypotheses (hypotheses.json).

Usage: python -m benchmark.summarize --results results.tsv --out summary/
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NUMERIC = ("ari", "pair_precision", "pair_recall", "n_singletons", "overlap_O", "N",
           "predict_s", "cost_pred", "cost_truth")
COMPARATORS = ("B1", "B2", "B3", "B4", "M1", "M2", "A1")


def load_results(path: str | Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:
        for c in NUMERIC:
            r[c] = math.nan if r.get(c) in (None, "", "NA") else float(r[c])
    return rows


class Boot:
    def __init__(self, cfg: dict) -> None:
        self.b = cfg["replicates"]
        self.alpha = (1 - cfg["ci"]) / 2
        self.rng = np.random.default_rng(cfg["seed"])

    def mean_ci(self, x: list[float]) -> tuple[float, float, float]:
        x = np.asarray(x, float)
        if len(x) == 0:
            return math.nan, math.nan, math.nan
        means = x[self.rng.integers(0, len(x), (self.b, len(x)))].mean(axis=1)
        return float(x.mean()), *np.quantile(means, [self.alpha, 1 - self.alpha]).tolist()

    def stratified_mean_ci(self, strata: list[list[float]]) -> tuple[float, float, float]:
        strata = [np.asarray(s, float) for s in strata if len(s)]
        if not strata:
            return math.nan, math.nan, math.nan
        point = float(np.mean([s.mean() for s in strata]))
        reps = np.mean([s[self.rng.integers(0, len(s), (self.b, len(s)))].mean(axis=1)
                        for s in strata], axis=0)
        return point, *np.quantile(reps, [self.alpha, 1 - self.alpha]).tolist()


def ok_ari(rows: list[dict]) -> dict[tuple[str, str], float]:
    """(case_id, method) -> ARI for successful runs."""
    return {(r["case_id"], r["method"]): r["ari"] for r in rows if r["status"] == "ok" and math.isfinite(r["ari"])}


def paired(rows: list[dict], ref: str, other: str) -> list[float]:
    ari = ok_ari(rows)
    cases = sorted({r["case_id"] for r in rows})
    return [ari[(c, ref)] - ari[(c, other)] for c in cases
            if (c, ref) in ari and (c, other) in ari]


def by(rows: list[dict], *keys: str) -> dict[tuple, list[dict]]:
    out: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in keys)].append(r)
    return dict(sorted(out.items()))


def sweep(rows: list[dict], factor: str, base_level) -> dict[float, list[dict]]:
    """Rows of a one-factor sweep keyed by level; the base scenario sits at base_level."""
    out: dict[float, list[dict]] = defaultdict(list)
    for r in rows:
        if r["scenario"].startswith(factor + "="):
            out[float(r["scenario"].split("=", 1)[1])].append(r)
        elif r["scenario"] == "base" and base_level is not None:
            out[float(base_level)].append(r)
    return dict(sorted(out.items()))


def o50(rows: list[dict], method: str, width: float = 0.05, min_n: int = 5) -> float:
    pts = [(r["overlap_O"], r["ari"]) for r in rows
           if r["method"] == method and r["status"] == "ok" and not math.isnan(r["overlap_O"])]
    bins: dict[int, list[float]] = defaultdict(list)
    for o, a in pts:
        index = min(int(math.floor(o / width + 1e-12)), math.ceil(1 / width) - 1)
        bins[index].append(a)
    curve = [((b + 0.5) * width, float(np.mean(v))) for b, v in sorted(bins.items())
             if len(v) >= min_n]
    if not curve:
        return math.nan
    for i, (c, a) in enumerate(curve):
        if a < 0.5:
            if i == 0:
                return c
            c0, a0 = curve[i - 1]
            return c0 + (a0 - 0.5) / (a0 - a) * (c - c0)
    return math.inf


def test_hypotheses(rows: list[dict], cfg: dict, boot: Boot) -> dict:
    ref = cfg["primary_method"]
    factors = cfg["base_levels"]
    rows = [r for r in rows if r["split"] == cfg.get("analysis_split", "test") and r["tree_kind"] == cfg["tree_kind"]
            and (r["scenario"] == "base" or r["scenario"].partition("=")[0] in factors
                 and "=" in r["scenario"])]
    report = {}

    levels = sweep(rows, "sigma_br", cfg["base_levels"]["sigma_br"])
    h1 = {}
    for x in ("B1", "B3"):
        means = {lv: float(np.mean(d)) for lv, rs in levels.items() if (d := paired(rs, ref, x))}
        top = max(levels) if levels else None
        ci = boot.mean_ci(paired(levels[top], ref, x)) if top is not None else (math.nan,) * 3
        slope = float(np.polyfit(list(means), list(means.values()), 1)[0]) if len(means) > 1 else math.nan
        h1[x] = {"mean_dARI_by_level": means, "slope": slope, "top_level": top,
                 "top_level_mean_ci": ci}
    if all(v["slope"] > 0 and v["top_level_mean_ci"][1] > 0 for v in h1.values()):
        v1 = "supported"
    elif any(v["top_level_mean_ci"][2] < 0 for v in h1.values()):
        v1 = "contradicted"
    else:
        v1 = "inconclusive"
    report["H1"] = {"verdict": v1, **h1}

    strata = [paired(rs, ref, "B2") for rs in by(rows, "scenario").values()]
    point, lo, hi = boot.stratified_mean_ci(strata)
    v2 = "inconclusive"
    if strata and all(strata):
        v2 = "supported" if lo > 0 else "contradicted" if hi < 0 else "inconclusive"
    report["H2"] = {"verdict": v2, "mean_dARI": point, "ci": [lo, hi],
                    "n_scenarios": len(strata),
                    "n_paired_scenarios": sum(1 for s in strata if s)}

    # O50 uses the realized overlap O, so the base level of g is not needed
    sep = [r for r in rows if r["scenario"] == "base" or r["scenario"].startswith("g=")]
    methods = (ref, "B1", "B2", "B3")
    ari = ok_ari(sep)
    cases = {case for case, _ in ari if all((case, m) in ari for m in methods)}
    vals = {m: o50([r for r in sep if r["case_id"] in cases], m) for m in methods}
    others = [vals[m] for m in ("B1", "B2", "B3")]
    if all(vals[ref] > o for o in others):
        v3 = "supported"
    elif all(vals[ref] < o for o in others):
        v3 = "contradicted"
    else:
        v3 = "inconclusive"
    report["H3"] = {"verdict": v3, "O50": vals, "n_common": len(cases),
                    "n_trees": len({r["case_id"] for r in sep})}
    return report


def json_safe(value):
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, float):
        if math.isnan(value):
            return None
        if math.isinf(value):
            return "not_reached"
    return value


def mean_defined(rows: list[dict], key: str) -> float:
    vals = [r[key] for r in rows if math.isfinite(r[key])]
    return float(np.mean(vals)) if vals else math.nan


def write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    def fmt(x):
        if isinstance(x, float):
            return "NA" if math.isnan(x) else f"{x:.4g}"
        return str(x)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(fmt(x) for x in r) + "\n")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Summarise benchmark results")
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--hypotheses", default=str(HERE / "hypotheses.json"))
    args = ap.parse_args(argv)
    cfg = json.loads(Path(args.hypotheses).read_text(encoding="utf-8"))
    boot = Boot(cfg["bootstrap"])
    rows = load_results(args.results)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ref = cfg["primary_method"]

    table = []
    for (split, scen, kind, m), rs in by(rows, "split", "scenario", "tree_kind", "method").items():
        ok = [r for r in rs if r["status"] == "ok"]
        mean, lo, hi = boot.mean_ci([r["ari"] for r in ok])
        table.append([split, scen, kind, m, len(rs), len(ok), len(ok) / len(rs), mean, lo, hi,
                      mean_defined(ok, "pair_precision"),
                      mean_defined(ok, "pair_recall"),
                      np.mean([r["n_singletons"] for r in ok]) if ok else math.nan,
                      np.median([r["N"] for r in rs if not math.isnan(r["N"])] or [math.nan]),
                      np.median([r["predict_s"] for r in ok]) if ok else math.nan])
    write_tsv(out / "summary_by_scenario.tsv",
              ["split", "scenario", "tree_kind", "method", "n_cases", "n_ok", "success_rate", "mean_ari",
               "ari_ci_low", "ari_ci_high", "mean_pair_precision", "mean_pair_recall",
               "mean_singletons", "median_N", "median_predict_s"], table)

    deltas = []
    for (split, scen, kind), rs in by(rows, "split", "scenario", "tree_kind").items():
        for x in COMPARATORS:
            if x == ref:
                continue
            d = paired(rs, ref, x)
            if d:
                deltas.append([split, scen, kind, ref, x, len(d), *boot.mean_ci(d)])
    write_tsv(out / "paired_delta.tsv", ["split", "scenario", "tree_kind", "reference", "comparator",
                                         "n_common", "mean_dARI", "ci_low", "ci_high"], deltas)

    diag = []
    classes = ("correct", "tie", "objective_mismatch", "unreachable", "search_suboptimal")
    for (split, scen, kind, m), rs in by(rows, "split", "scenario", "tree_kind", "method").items():
        ok = [r for r in rs if r["status"] == "ok" and r.get("error_class") not in ("", "NA")]
        if not ok:
            continue
        reach = [r for r in ok if r["truth_reachable"] == "yes"]
        optimal = [r for r in reach if r["error_class"] in ("correct", "tie")]
        diag.append([split, scen, kind, m, len(ok), len(reach),
                     len(optimal) / len(reach) if reach else math.nan,
                     *[sum(r["error_class"] == c for r in ok) for c in classes]])
    write_tsv(out / "dp_diagnostics.tsv", ["split", "scenario", "tree_kind", "method", "n_ok",
                                           "n_reachable", "truth_optimal_rate", *classes], diag)

    report = test_hypotheses(rows, cfg, boot)
    (out / "hypotheses_report.json").write_text(json.dumps(json_safe(report), indent=2, allow_nan=False),
                                                encoding="utf-8")
    print(f"tables written to {out}")
    for h, v in report.items():
        print(f"{h}: {v['verdict']}")


if __name__ == "__main__":
    main()
