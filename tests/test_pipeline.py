"""Exercise the normal inputs and outputs of the clustering pipeline.

Pseudocode
    Write small trees, manifests and reference labels to temporary files
    Run the single-tree command and the benchmark on the examples
    Check the result tables and the messages from invalid inputs
"""

import csv
import subprocess
import sys
from pathlib import Path

from src.benchmark import run_benchmark, summarize
from src.benchmark.method_registry import METHODS
from src.dataset_io.prepare_case import prepare_case
from src.dataset_io.simulated_datasets import load_simulated_case

CODE = Path(__file__).resolve().parents[1]
DEMO = "((g01:1,g02:1):4,(g03:1,g04:1):4);\n"


def _rows(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _demo_case(tmp_path, truth_lines):
    tree_path = tmp_path.joinpath("demo.nwk")
    labels_path = tmp_path.joinpath("truth.tsv")
    tree_path.write_text(DEMO, encoding="utf-8")
    labels_path.write_text("gene_id\tfamily_id\n" + "".join(truth_lines), encoding="utf-8")
    manifest = tmp_path.joinpath("cases.tsv")
    manifest.write_text("case_id\tbase_id\tsplit\tscenario\ttree_kind\ttree_path\ttruth_path\tk\n"
                        "demo01_true\tdemo01\tdevelopment\tdifficulty/k2/easy\tsimulated_true\tdemo.nwk\t"
                        "truth.tsv\t2\n", encoding="utf-8")
    return manifest


def test_demo_case_and_shuffled_renamed_truth(tmp_path):
    folder_a = tmp_path.joinpath("a")
    folder_b = tmp_path.joinpath("b")
    folder_a.mkdir()
    folder_b.mkdir()
    a = _demo_case(folder_a, ["g01\tB\n", "g02\tB\n", "g03\tA\n", "g04\tA\n"])
    b = _demo_case(folder_b, ["g04\tx\n", "g02\ty\n", "g03\tx\n", "g01\ty\n"])
    results_a = tmp_path.joinpath("ra.tsv")
    results_b = tmp_path.joinpath("rb.tsv")
    run_benchmark.main(["--cases", str(a), "--out", str(results_a)])
    run_benchmark.main(["--cases", str(b), "--out", str(results_b)])
    ra, rb = _rows(results_a), _rows(results_b)
    assert [r["method"] for r in ra] == list(METHODS)
    assert all(r["status"] == "ok" for r in ra)
    m1 = next(r for r in ra if r["method"] == "M1")
    assert m1["ari"] == "1" and m1["N"] == "4" and m1["error_class"] == "correct"
    assert m1["exact_recovery"] == "yes"
    assert [r["ari"] for r in ra] == [r["ari"] for r in rb]


def test_missing_gene_in_truth_is_reported_not_dropped(tmp_path):
    manifest = _demo_case(tmp_path, ["g01\tB\n", "g02\tB\n", "g03\tA\n"])
    output = tmp_path.joinpath("r.tsv")
    run_benchmark.main(["--cases", str(manifest), "--out", str(output)])
    rows = _rows(output)
    assert len(rows) == len(METHODS)
    assert all(r["status"].startswith("DATA_ERROR") for r in rows)


def test_wrong_family_count_in_case_manifest_is_data_error(tmp_path):
    manifest = _demo_case(tmp_path, [f"g{i:02d}\tA\n" for i in range(1, 5)])
    output = tmp_path.joinpath("results.tsv")
    run_benchmark.main(["--cases", str(manifest), "--methods", "M1", "--out", str(output)])
    assert "number of truth families differs from k" in _rows(output)[0]["status"]


def test_anonymous_ids_match_across_tree_variants(tmp_path):
    metadata = tmp_path.joinpath("metadata.json")
    true_tree = tmp_path.joinpath("true_gene_tree.nwk")
    labels = tmp_path.joinpath("labels.tsv")
    metadata.write_text('{"family_count": 2}', encoding="utf-8")
    true_tree.write_text("((F1a:1,F1b:1):4,(F2a:1,F2b:1):4);", encoding="utf-8")
    labels.write_text("leaf\tfamily\nF1a\tF1\nF1b\tF1\nF2a\tF2\nF2b\tF2\n", encoding="utf-8")
    inferred = tmp_path.joinpath("inferred.nwk")
    inferred.write_text("((F2b:2,F2a:1):4,(F1a:1,F1b:1):4);", encoding="utf-8")
    truth_case = load_simulated_case(tmp_path)
    inferred_case = load_simulated_case(tmp_path, tree_path=inferred)
    assert truth_case.base_id == inferred_case.base_id and truth_case.case_id != inferred_case.case_id
    prepared = prepare_case(truth_case)
    other = prepare_case(inferred_case)
    assert prepared.original_id_by_leaf == other.original_id_by_leaf
    assert prepared.reference_labels == other.reference_labels
    assert "F1" not in prepared.newick and "F2" not in prepared.newick
    assert "gene_000001" in prepared.newick


def test_simulator_manifest_scores_valid_case_after_invalid_labels(tmp_path):
    manifest = tmp_path.joinpath("manifest.tsv")
    manifest.write_text("folder\ndifficulty/k2/easy/rep_001\ndifficulty/k2/easy/rep_002\n", encoding="utf-8")
    for index, families in enumerate(("AAAA", "AABB"), start=1):
        sample = tmp_path.joinpath("difficulty", "k2", "easy", f"rep_{index:03d}")
        sample.mkdir(parents=True)
        tree_path = sample.joinpath("true_gene_tree.nwk")
        metadata_path = sample.joinpath("metadata.json")
        labels_path = sample.joinpath("labels.tsv")
        tree_path.write_text(DEMO, encoding="utf-8")
        metadata_path.write_text('{"family_count": 2}', encoding="utf-8")
        labels_path.write_text(
            "leaf\tfamily\n" + "".join(f"g{i:02d}\t{family}\n" for i, family in enumerate(families, start=1)),
            encoding="utf-8",
        )

    output = tmp_path.joinpath("results.tsv")
    run_benchmark.main(["--manifest", str(manifest), "--split", "test", "--methods", "M1", "--out", str(output)])
    invalid, valid = _rows(output)
    assert invalid["status"].startswith("DATA_ERROR") and "number of truth families" in invalid["status"]
    assert valid["case_id"] == "difficulty/k2/easy/rep_002"
    assert valid["tree_kind"] == "simulated_true" and valid["k_target"] == "2"
    assert valid["split"] == "test"
    assert valid["status"] == "ok" and valid["exact_recovery"] == "yes"


def test_benchmark_summary_pipeline(tmp_path):
    manifest = _demo_case(tmp_path, ["g01\tA\n", "g02\tA\n", "g03\tB\n", "g04\tB\n"])
    with manifest.open("a", encoding="utf-8") as handle:
        for index, scenario in enumerate(("difficulty/k2/easy", "difficulty/k2/hard", "size/k2/low"), start=2):
            split = "test" if index == 2 else "development"
            handle.write(f"case{index}\tcase{index}\t{split}\t{scenario}\tsimulated_true\t"
                         "demo.nwk\ttruth.tsv\t2\n")
    results_path = tmp_path.joinpath("results.tsv")
    run_benchmark.main(["--cases", str(manifest), "--out", str(results_path)])
    rows = _rows(results_path)
    assert len(rows) == 4 * len(METHODS)
    assert all(r["status"] == "ok" for r in rows)
    assert all(r["error_class"] != "search_suboptimal" for r in rows)
    summary = tmp_path.joinpath("s")
    summarize.main(["--results", str(results_path), "--out", str(summary)])
    assert {file.name for file in summary.iterdir()} == {
        "summary_by_scenario.tsv", "paired_delta.tsv", "dp_diagnostics.tsv",
    }
    assert {row["reference"] for row in _rows(summary.joinpath("paired_delta.tsv"))} == {"M1"}
    easy = [row for row in _rows(summary.joinpath("summary_by_scenario.tsv"))
            if row["scenario"] == "difficulty/k2/easy" and row["method"] == "M1"]
    assert {(row["split"], row["n_cases"]) for row in easy} == {("test", "1"), ("development", "1")}


def test_cli_outputs_and_errors(tmp_path):
    tree = tmp_path.joinpath("demo.nwk")
    tree.write_text(DEMO, encoding="utf-8")
    script = CODE.joinpath("run_cluster.py")
    run = [sys.executable, str(script), "--tree", str(tree)]
    out = tmp_path.joinpath("nested", "ok")
    subprocess.run(run + ["--k", "2", "--out", str(out)], cwd=CODE)
    assert {path.name for path in out.iterdir()} == {"clusters.tsv", "cut_edges.tsv"}
    clusters_path = out.joinpath("clusters.tsv")
    cut_edges_path = out.joinpath("cut_edges.tsv")
    clusters = _rows(clusters_path)
    assert [(r["gene_id"], r["cluster_id"]) for r in clusters] == [
        ("g01", "1"), ("g02", "1"), ("g03", "2"), ("g04", "2")]
    cut = _rows(cut_edges_path)
    assert len(cut) == 1 and set(cut[0]["genes_below"].split(",")) in ({"g01", "g02"},
                                                                       {"g03", "g04"})
    invalid_size = subprocess.run(run + ["--k", "2", "--min-size", "0", "--out", str(out)],
                                  cwd=CODE, capture_output=True, text=True)
    assert invalid_size.stderr.strip() == "min_size must be a positive integer"
    assert _rows(clusters_path) == clusters
    assert _rows(cut_edges_path) == cut
    for k, message in (("9", "k must be an integer"), ("3", "no edge-cut partition")):
        out = tmp_path.joinpath(f"k{k}")
        res = subprocess.run(run + ["--k", k, "--out", str(out)], cwd=CODE,
                             capture_output=True, text=True)
        assert message in res.stderr
        assert not out.exists()
    bad = tmp_path.joinpath("bad.nwk")
    bad_output = tmp_path.joinpath("bad")
    bad.write_text("((g01,g02):1,g03:1);", encoding="utf-8")
    res = subprocess.run([sys.executable, str(script), "--tree", str(bad),
                          "--k", "2", "--out", str(bad_output)], cwd=CODE,
                         capture_output=True, text=True)
    assert "missing branch length" in res.stderr
    assert not bad_output.exists()
    missing = tmp_path.joinpath("missing")
    missing_tree = tmp_path.joinpath("missing.nwk")
    res = subprocess.run([sys.executable, str(script), "--tree", str(missing_tree), "--k", "2",
                          "--out", str(missing)], cwd=CODE, capture_output=True, text=True)
    assert "missing.nwk" in res.stderr
    assert not missing.exists()
