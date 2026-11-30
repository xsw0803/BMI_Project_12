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
from src.benchmark.run_benchmark import METHODS, load_simulated_case, prepare_case

CODE = Path(__file__).resolve().parents[2]
DEMO = "((g01:1,g02:1):4,(g03:1,g04:1):4);\n"


def _rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _demo_case(tmp_path, truth_lines):
    tree_path = tmp_path.joinpath("demo.nwk")
    labels_path = tmp_path.joinpath("truth.tsv")
    tree_path.write_text(DEMO)
    labels_path.write_text("gene_id\tfamily_id\n" + "".join(truth_lines))
    manifest = tmp_path.joinpath("cases.tsv")
    manifest.write_text("case_id\tbase_id\tsplit\tscenario\ttree_kind\ttree_path\ttruth_path\tk\n"
                        "demo01_true\tdemo01\tdevelopment\tdifficulty/k2/easy\tsimulated_true\tdemo.nwk\t"
                        "truth.tsv\t2\n")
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
    methods = []
    scores_a = []
    m1 = None
    for row in ra:
        assert row["status"] == "ok"
        methods.append(row["method"])
        scores_a.append(row["ari"])
        if row["method"] == "M1":
            m1 = row
    assert methods == list(METHODS)
    assert m1 is not None
    assert m1["ari"] == "1" and m1["N"] == "4" and m1["error_class"] == "correct"
    assert m1["exact_recovery"] == "yes"
    scores_b = []
    for row in rb:
        scores_b.append(row["ari"])
    assert scores_a == scores_b


def test_missing_gene_in_truth_is_reported_not_dropped(tmp_path):
    manifest = _demo_case(tmp_path, ["g01\tB\n", "g02\tB\n", "g03\tA\n"])
    output = tmp_path.joinpath("r.tsv")
    run_benchmark.main(["--cases", str(manifest), "--out", str(output)])
    rows = _rows(output)
    assert len(rows) == len(METHODS)
    for row in rows:
        assert row["status"].startswith("DATA_ERROR")


def test_wrong_family_count_is_data_error(tmp_path):
    labels = []
    for i in range(1, 5):
        labels.append(f"g{i:02d}\tA\n")
    manifest = _demo_case(tmp_path, labels)
    output = tmp_path.joinpath("results.tsv")
    run_benchmark.main(["--cases", str(manifest), "--methods", "M1", "--out", str(output)])
    assert "number of truth families differs from k" in _rows(output)[0]["status"]


def test_anonymous_ids_match_across_tree_variants(tmp_path):
    metadata = tmp_path.joinpath("metadata.json")
    true_tree = tmp_path.joinpath("true_gene_tree.nwk")
    labels = tmp_path.joinpath("labels.tsv")
    metadata.write_text('{"family_count": 2}')
    true_tree.write_text("((F1a:1,F1b:1):4,(F2a:1,F2b:1):4);")
    labels.write_text("leaf\tfamily\nF1a\tF1\nF1b\tF1\nF2a\tF2\nF2b\tF2\n")
    inferred = tmp_path.joinpath("inferred.nwk")
    inferred.write_text("((F2b:2,F2a:1):4,(F1a:1,F1b:1):4);")
    truth_case = load_simulated_case(tmp_path)
    inferred_case = load_simulated_case(tmp_path, tree_path=inferred)
    assert truth_case["base_id"] == inferred_case["base_id"]
    assert truth_case["case_id"] != inferred_case["case_id"]
    prepared = prepare_case(truth_case)
    other = prepare_case(inferred_case)
    assert prepared["aliases"] == other["aliases"]
    assert prepared["labels"] == other["labels"]
    assert "F1" not in prepared["newick"] and "F2" not in prepared["newick"]
    assert "gene_000001" in prepared["newick"]


def test_simulator_manifest_scores_valid_case_after_invalid_labels(tmp_path):
    manifest = tmp_path.joinpath("manifest.tsv")
    manifest.write_text("folder\ndifficulty/k2/easy/rep_001\ndifficulty/k2/easy/rep_002\n")
    for index, families in enumerate(("AAAA", "AABB"), start=1):
        sample = tmp_path.joinpath("difficulty", "k2", "easy", f"rep_{index:03d}")
        sample.mkdir(parents=True)
        tree_path = sample.joinpath("true_gene_tree.nwk")
        metadata_path = sample.joinpath("metadata.json")
        labels_path = sample.joinpath("labels.tsv")
        tree_path.write_text(DEMO)
        metadata_path.write_text('{"family_count": 2}')
        label_lines = ["leaf\tfamily\n"]
        for i, family in enumerate(families, start=1):
            label_lines.append(f"g{i:02d}\t{family}\n")
        labels_path.write_text("".join(label_lines))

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
    with manifest.open("a") as handle:
        for index, scenario in enumerate(("difficulty/k2/easy", "difficulty/k2/hard", "size/k2/low"), start=2):
            split = "development"
            if index == 2:
                split = "test"
            handle.write(f"case{index}\tcase{index}\t{split}\t{scenario}\tsimulated_true\t"
                         "demo.nwk\ttruth.tsv\t2\n")
    results_path = tmp_path.joinpath("results.tsv")
    run_benchmark.main(["--cases", str(manifest), "--out", str(results_path)])
    rows = _rows(results_path)
    assert len(rows) == 4 * len(METHODS)
    for row in rows:
        assert row["status"] == "ok"
        assert row["error_class"] != "search_suboptimal"
    summary = tmp_path.joinpath("s")
    summarize.main(["--results", str(results_path), "--out", str(summary)])
    summary_files = set()
    for file in summary.iterdir():
        summary_files.add(file.name)
    assert summary_files == {"summary_by_scenario.tsv", "paired_delta.tsv", "dp_diagnostics.tsv"}
    references = set()
    for row in _rows(summary.joinpath("paired_delta.tsv")):
        references.add(row["reference"])
    assert references == {"M1"}
    easy_splits = set()
    for row in _rows(summary.joinpath("summary_by_scenario.tsv")):
        if row["scenario"] == "difficulty/k2/easy" and row["method"] == "M1":
            easy_splits.add((row["split"], row["n_cases"]))
    assert easy_splits == {("test", "1"), ("development", "1")}


def test_cli_outputs_and_errors(tmp_path):
    tree = tmp_path.joinpath("tree.nwk")
    tree.write_text(DEMO)
    script = CODE.joinpath("run_cluster.py")
    run = [sys.executable, str(script)]
    results_dir = tmp_path.joinpath("results")
    out = results_dir.joinpath("tree_k2")
    subprocess.run(run, input="2\n", cwd=tmp_path, text=True)
    output_files = set()
    for path in out.iterdir():
        output_files.add(path.name)
    assert output_files == {"clusters.tsv", "cut_edges.tsv"}
    clusters_path = out.joinpath("clusters.tsv")
    cut_edges_path = out.joinpath("cut_edges.tsv")
    clusters = []
    for row in _rows(clusters_path):
        clusters.append((row["gene_id"], row["cluster_id"]))
    assert clusters == [
        ("g01", "1"), ("g02", "1"), ("g03", "2"), ("g04", "2")]
    cut = _rows(cut_edges_path)
    assert len(cut) == 1
    child = cut[0]["child_node"]
    assert child in {"1", "4"}
    assert cut[0] == {"child_node": child, "parent_node": "0", "length": "4.0"}
    for k, message in (("9", "k must be an integer"), ("3", "no edge-cut partition"),
                       ("two", "ValueError")):
        res = subprocess.run(run, input=f"{k}\n", cwd=tmp_path, capture_output=True, text=True)
        assert message in res.stderr
        assert not results_dir.joinpath(f"tree_k{k}").exists()

    empty_dir = tmp_path.joinpath("empty")
    empty_dir.mkdir()
    res = subprocess.run(run, input="2\n", cwd=empty_dir, capture_output=True, text=True)
    assert "tree.nwk" in res.stderr
    assert not empty_dir.joinpath("results").exists()
