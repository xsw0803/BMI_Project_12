import csv
import json
import subprocess
import sys
from pathlib import Path

from benchmark import import_simulator, run_benchmark, summarize, toy_cases
from benchmark.methods import METHODS

CODE = Path(__file__).resolve().parents[1]
DEMO = "((g01:1,g02:1):4,(g03:1,g04:1):4);\n"


def _rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _demo_case(tmp_path: Path, truth_lines: list[str]) -> Path:
    (tmp_path / "demo.nwk").write_text(DEMO, encoding="utf-8")
    (tmp_path / "truth.tsv").write_text("gene_id\tfamily_id\n" + "".join(truth_lines),
                                        encoding="utf-8")
    manifest = tmp_path / "cases.tsv"
    manifest.write_text("case_id\tbase_id\tsplit\tscenario\ttree_kind\ttree_path\ttruth_path\tk\n"
                        "demo01_true\tdemo01\tdevelopment\tbase\tsimulated_true\tdemo.nwk\t"
                        "truth.tsv\t2\n", encoding="utf-8")
    return manifest


def test_demo_case_and_shuffled_renamed_truth(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    a = _demo_case(tmp_path / "a", ["g01\tB\n", "g02\tB\n", "g03\tA\n", "g04\tA\n"])
    b = _demo_case(tmp_path / "b", ["g04\tx\n", "g02\ty\n", "g03\tx\n", "g01\ty\n"])
    run_benchmark.main(["--cases", str(a), "--out", str(tmp_path / "ra.tsv")])
    run_benchmark.main(["--cases", str(b), "--out", str(tmp_path / "rb.tsv")])
    ra, rb = _rows(tmp_path / "ra.tsv"), _rows(tmp_path / "rb.tsv")
    assert [r["method"] for r in ra] == list(METHODS)
    assert all(r["status"] == "ok" for r in ra)
    m1 = next(r for r in ra if r["method"] == "M1")
    assert m1["ari"] == "1" and m1["N"] == "4" and m1["error_class"] == "correct"
    assert [r["ari"] for r in ra] == [r["ari"] for r in rb]


def test_missing_gene_in_truth_is_reported_not_dropped(tmp_path):
    manifest = _demo_case(tmp_path, ["g01\tB\n", "g02\tB\n", "g03\tA\n"])
    run_benchmark.main(["--cases", str(manifest), "--out", str(tmp_path / "r.tsv")])
    rows = _rows(tmp_path / "r.tsv")
    assert len(rows) == len(METHODS)
    assert all(r["status"].startswith("DATA_ERROR") for r in rows)


def test_toy_pipeline_end_to_end(tmp_path):
    manifest = toy_cases.write_cases(tmp_path / "toy", reps=1,
                                     only=["base", "sigma_br=0.6", "g=0.05", "k=2"])
    run_benchmark.main(["--cases", str(manifest), "--out", str(tmp_path / "results.tsv")])
    rows = _rows(tmp_path / "results.tsv")
    assert len(rows) == 4 * len(METHODS)
    assert all(r["status"] == "ok" for r in rows)
    assert all(r["error_class"] != "search_suboptimal" for r in rows)
    summarize.main(["--results", str(tmp_path / "results.tsv"), "--out", str(tmp_path / "s")])
    report = json.loads((tmp_path / "s" / "hypotheses_report.json").read_text())
    assert set(report) == {"H1", "H2", "H3"}
    assert {report[h]["verdict"] for h in report} == {"inconclusive"}
    assert report["H2"]["n_scenarios"] == 0
    assert report["H3"]["O50"]["M1"] is None
    for name in ("summary_by_scenario.tsv", "paired_delta.tsv", "dp_diagnostics.tsv"):
        assert (tmp_path / "s" / name).exists()


def test_cli_outputs_and_errors(tmp_path):
    tree = tmp_path / "demo.nwk"
    tree.write_text(DEMO, encoding="utf-8")
    run = [sys.executable, str(CODE / "run_cluster.py"), "--tree", str(tree)]
    ok = subprocess.run(run + ["--k", "2", "--out", str(tmp_path / "ok")], cwd=CODE)
    assert ok.returncode == 0
    clusters = _rows(tmp_path / "ok" / "clusters.tsv")
    assert [(r["gene_id"], r["cluster_id"]) for r in clusters] == [
        ("g01", "1"), ("g02", "1"), ("g03", "2"), ("g04", "2")]
    cut = _rows(tmp_path / "ok" / "cut_edges.tsv")
    assert len(cut) == 1 and set(cut[0]["genes_below"].split(",")) in ({"g01", "g02"},
                                                                       {"g03", "g04"})
    for k, status in (("9", "INVALID_K"), ("3", "NO_LEGAL_PARTITION")):
        out = tmp_path / f"k{k}"
        res = subprocess.run(run + ["--k", k, "--out", str(out)], cwd=CODE,
                             capture_output=True)
        assert res.returncode == 1
        assert json.loads((out / "run.json").read_text())["status"] == status
    bad = tmp_path / "bad.nwk"
    bad.write_text("((g01,g02):1,g03:1);", encoding="utf-8")
    res = subprocess.run([sys.executable, str(CODE / "run_cluster.py"), "--tree", str(bad),
                          "--k", "2", "--out", str(tmp_path / "bad")], cwd=CODE,
                         capture_output=True)
    assert res.returncode == 1
    assert json.loads((tmp_path / "bad" / "run.json").read_text())["status"] == "PARSE_ERROR"


def test_wrong_k_in_truth_marks_case_as_data_error(tmp_path):
    manifest = _demo_case(tmp_path, ["g01\tA\n", "g02\tA\n", "g03\tA\n", "g04\tA\n"])
    out = tmp_path / "results.tsv"
    run_benchmark.main(["--cases", str(manifest), "--out", str(out), "--methods", "M1"])
    assert "number of truth families differs from k" in _rows(out)[0]["status"]


def test_held_out_hypotheses_exclude_development_rows():
    cfg = json.loads((CODE / "benchmark" / "hypotheses.json").read_text())
    rows = [
        dict(case_id=split, split=split, tree_kind="simulated_true", scenario="base",
             method=method, ari=ari, status="ok", overlap_O=0.0)
        for split, scores in (("development", (0.1, 1.0)), ("test", (1.0, 0.5)))
        for method, ari in zip(("M1", "B2"), scores)
    ]
    report = summarize.test_hypotheses(rows, cfg, summarize.Boot(cfg["bootstrap"]))
    assert report["H2"]["mean_dARI"] == 0.5
    assert report["H3"]["n_common"] == 0


def test_simulator_adapter_anonymizes_family_bearing_ids(tmp_path):
    (tmp_path / "manifest.tsv").write_text(
        "experiment\tcondition\treplicate\tfolder\tk\n"
        "difficulty\teasy\t1\tinput\t2\n", encoding="utf-8")
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    (input_dir / "true_gene_tree.nwk").write_text(
        "((F1a:1,F1b:1):4,(F2a:1,F2b:1):4);", encoding="utf-8")
    (input_dir / "labels.tsv").write_text(
        "leaf\tfamily\tspecies\tcopy\nF1a\tF1\tS1\t1\nF1b\tF1\tS2\t1\n"
        "F2a\tF2\tS1\t1\nF2b\tF2\tS2\t1\n", encoding="utf-8")
    cases = import_simulator.import_cases(tmp_path / "manifest.tsv", tmp_path / "converted",
                                          "development", 42)
    case = _rows(cases)[0]
    text = (cases.parent / case["tree_path"]).read_text()
    assert "F1" not in text and "F2" not in text and "g00001" in text
    out = tmp_path / "results.tsv"
    run_benchmark.main(["--cases", str(cases), "--out", str(out), "--methods", "M1"])
    assert _rows(out)[0]["ari"] == "1"
