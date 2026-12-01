# BMI3 Project 12 · Phylogenetic Tree-Based Clustering

This project clusters genes by cutting branches in a phylogenetic tree. The main method, `q_dp_min2`, uses exact dynamic programming to find the lowest-cost split into `k` connected clusters, each with at least two genes. A cluster's cost is the sum of its pairwise tree distances divided by its size.

## Quick start

Open a terminal in the directory containing `run_cluster.py`. The pinned dependencies were recorded with Python 3.14.3 on Windows.

```bash
python -m pip install -r src/requirements.txt
python run_cluster.py
```

The script first benchmarks six methods on the 120 prepared trees in `data/simulated/`. The development and test sets contain 60 trees each. Each `manifest.tsv` gives the target number of clusters and the directory for each sample. The benchmark reads `true_gene_tree.nwk` for clustering and `labels.tsv` for scoring.

With no `tree.nwk` in the project root, the program finishes after writing the benchmark tables.

## Try the example tree

Copy `data/examples/demo.nwk` into the project root, next to `run_cluster.py`, and name the copy `tree.nwk`.

```text
BMI_Project_12/
├── run_cluster.py
└── tree.nwk
```

The example is a Newick tree with four genes. The numbers after the colons are branch lengths.

```newick
((g01:1,g02:1):4,(g03:1,g04:1):4);
```

Run `python run_cluster.py` again. After the benchmark finishes, enter `2` at the `Number of clusters (k) =` prompt. The example groups `g01` with `g02` and `g03` with `g04`.

To use your own gene tree, save it as `tree.nwk` in the same location. Use unique leaf names without spaces or quotes, finite nonnegative branch lengths, and a final semicolon.

## Outputs

| File | Contents |
| --- | --- |
| `results/simulated_benchmark.tsv` | One row per tree and method, with run status, adjusted Rand index (ARI), runtime, pairwise precision and recall, and the number of single-gene clusters |
| `results/simulated_benchmark_summary.tsv` | Success rates and summary statistics grouped by dataset split, experiment, condition, target `k`, and method |
| `results/tree_k2/clusters.tsv` | Each gene and its assigned cluster for the example run |
| `results/tree_k2/cut_edges.tsv` | The child node, parent node, and length of each cut branch for the example run |

## Code layout

| Path | Purpose |
| --- | --- |
| `run_cluster.py` | Runs the benchmark and clusters a single tree when `tree.nwk` is present |
| `src/input/gene_tree.py` | Reads and writes Newick trees and provides tree operations such as path distances |
| `src/tree_clustering/` | `dp.py` sets up the objective, `forward_dp.py` computes the best cost, and `backtrack.py` recovers the cuts and gene groups |
| `src/benchmark/` | `run_benchmark.py` reads samples and writes results, `methods.py` defines the comparisons, and `score.py` evaluates the groups. `run_sensitivity.py` compares minimum cluster sizes of one and two |
| `data/` | Example tree, prepared simulations, and real gene trees with reference labels |
| `results/` | Benchmark and sensitivity results |

The benchmark evaluates q-DP, PD-DP with a branch-length objective, longest-edge cuts, Ward clustering on square-root tree distances, TreeCluster, and UPGMA.

## Optional commands

From the project root, you can run the benchmark and sensitivity analysis separately.

```bash
python -m src.benchmark.run_benchmark
python -m src.benchmark.run_sensitivity
```
