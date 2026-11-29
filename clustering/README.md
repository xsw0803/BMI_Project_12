# Tree-cut clustering and benchmarking

This package implements the clustering and evaluation components of BMI3 ICA Project 12. It assigns every gene in a branch-length Newick tree to one of a supplied number of groups, `k`. The prediction step uses the tree and `k`. Family labels are supplied separately for evaluation.

## Setup and quick start

Run from this directory. The pinned requirements were verified with Python 3.14.0 on macOS arm64. Use `.venv\Scripts\python.exe` in place of `.venv/bin/python` on Windows.

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m pytest
.venv/bin/python run_cluster.py --tree examples/demo.nwk --k 2 --out runs/demo
.venv/bin/python -m benchmark.run_benchmark --cases examples/cases.tsv --out runs/demo/results.tsv
.venv/bin/python -m benchmark.summarize --results runs/demo/results.tsv --out runs/demo/summary
```

The demo groups `g01/g02` and `g03/g04` together. The default method returns a total cost of 2 and an adjusted Rand index (ARI) of 1.

The input is one UTF-8 Newick tree with distinct, nonempty, unquoted leaf IDs and finite, nonnegative lengths on all non-root edges. The parser accepts zero-length edges, multifurcations, and unary nodes. A root stem length and internal labels are ignored. Pass `--objective pd` for the branch-length-sum objective or `--min-size 1` to allow singleton clusters. The default is `q` with a minimum of two genes per group, reflecting the project's simulated multi-gene family definition.

| Output | Contents |
| --- | --- |
| `clusters.tsv` | `gene_id` and `cluster_id` for each leaf. Cluster IDs are ordered by the smallest gene ID in each cluster. |
| `cut_edges.tsv` | The `k - 1` cuts, their endpoints in the input tree, lengths, and gene IDs on the child side. |
| `run.json` | Status, input hash, parameters, runtime, Python and NumPy versions, and objective value by cluster. |

The CLI exits with status 1 on an input error, invalid parameter, or infeasible partition. For example, a star with four leaves cannot be cut into two groups of size at least two. If all gene-to-gene distances are zero, a feasible partition is returned with status `DEGENERATE_ZERO_DISTANCE`. Use a dedicated output directory for each run.

## Algorithm and limits

The candidate partitions come from deleting `k - 1` tree edges. For a cluster of size *n*, the default cost is the sum of pairwise path distances divided by *n*. An edge of length *w* contributes `w × a × (n - a) / n`, where *a* genes from that cluster lie on one side. In the PD objective the edge contributes *w* when it lies on a path between two cluster members.

The dynamic program records the number of closed groups, the number of genes already in the open group, and the open group's eventual size. Declaring the eventual size makes the contribution of each retained edge local. A cut closes a group only if its final size is met. Backtracking finds an optimum of the chosen objective over feasible edge cuts, up to floating-point precision. The optimal value is independent of rooting in exact arithmetic. Equal-cost or nearly equal-cost partitions may resolve differently.

With *N* leaves and O(*N*) vertices, the dense implementation takes O(*k*²*N*³) time and up to O(*kN*³) traceback memory. Deep, unbalanced trees are especially demanding. Use `benchmark.runtime_scaling` to measure runtime and traced allocations at fixed *k*. These allocation measurements differ from process resident memory.

An objective optimum can still split a reference family or merge two families. The default size constraint excludes reference singletons. A reference partition is unreachable if the minimal subtrees spanning two reference groups share a vertex. Long terminal branches and differences in evolutionary rate can also change which feasible partition has the lowest cost.

## Benchmark inputs and methods

A `cases.tsv` row supplies `case_id`, `base_id`, `split`, `scenario`, `tree_kind`, `tree_path`, `truth_path`, and `k`. Paths are relative to the manifest directory. Case IDs must be unique. Use the same `base_id` for true and inferred trees from the same simulation history, with separate case IDs and `tree_kind` values. Truth files contain `gene_id` and `family_id`, with exactly one row per leaf and exactly `k` families.

All methods see the same tree, serialized with the biological root removed and an internal root chosen using the smallest anonymous gene ID. Predictors receive only that Newick string and `k`. Use anonymous IDs generated independently of the family assignments.

| ID | Method |
| --- | --- |
| M1 | Exact tree-cut DP minimizing the sum of cluster compactness costs, minimum size 2 |
| B1 | Greedy cuts of the longest branches that keep every component gene-bearing |
| B2 | Ward linkage on the square root of tree path distances |
| B3 | TreeCluster 1.0.5 `max`, searching diameter thresholds for exactly `k` groups. Some inputs return `K_UNATTAINABLE`. |
| B4 | Average linkage (UPGMA) on tree path distances |
| M2 | Exact tree-cut DP minimizing the sum of spanning subtree lengths, minimum size 2 |
| A1 | M1 with minimum size 1 |

Square-root path distances are Euclidean. Ward greedily minimizes the increase in within-group sum of squares, the compactness criterion used by M1. The M1/B2 comparison changes the candidate space, the search strategy, and the minimum size rule. It can measure performance differences between methods, while a causal claim about the effect of topology alone requires a more closely matched comparison. [SciPy linkage documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html)

B3 invokes the published package's `max` implementation. [Balaban et al., 2019](https://doi.org/10.1371/journal.pone.0221068)

### Run on the repository simulator

From the repository root, generate a small pilot with `python simulator/benchmark/generate_benchmark.py --out simulator_runs/pilot --replicates 1`. Then return to the clustering directory.

```bash
.venv/bin/python -m benchmark.import_simulator --manifest ../simulator_runs/pilot/manifest.tsv --out runs/pilot
.venv/bin/python -m benchmark.run_benchmark --cases runs/pilot/cases.tsv --out runs/pilot/results.tsv
.venv/bin/python -m benchmark.summarize --results runs/pilot/results.tsv --out runs/pilot/summary
.venv/bin/python -m benchmark.reroot_test --cases runs/pilot/cases.tsv --out runs/pilot/reroot.tsv
.venv/bin/python -m benchmark.runtime_scaling --cases runs/pilot/cases.tsv --out runs/pilot/runtime.tsv
```

The adapter reads `true_gene_tree.nwk` and `labels.tsv` for each simulator case and assigns anonymous leaf IDs reproducibly. It defaults to `development` and preserves the simulator's difficulty and size conditions in the scenario labels. To evaluate inferred trees, rename their leaves using the per-case mapping in `leaf_ids/`, then prepare matching manifest rows. The simulator can share starting seeds across conditions. Keep all cases from the same starting seed in the same split when preparing held-out data.

### Read the outputs

- `results.tsv` records coverage, ARI, pairwise precision and recall, overlap of within- and between-family path distances, prediction time, failure status, and DP diagnostics. A DP diagnostic distinguishes unreachable truth, a preference for a different partition, and an objective tie.
- `summary_by_scenario.tsv`, `paired_delta.tsv`, and `dp_diagnostics.tsv` keep splits and tree types separate. Pairwise differences use the same trees for both methods. Check success rates alongside the differences. Pilot cells with one tree provide a pipeline check and have no useful precision estimate.
- `hypotheses_report.json` evaluates the draft one-factor design in `benchmark/hypotheses.json` on held-out `simulated_true` cases labelled `test`. It excludes the toy and repository simulator scenarios. The repository simulator varies multiple parameters in its difficulty series. Analyze those combined conditions directly, and record a matching analysis protocol before drawing formal conclusions.
- `benchmark.toy_cases` generates additional pipeline fixtures. The full ICA benchmark also needs sufficient independent repeats and a frozen analysis plan.

## Validation and layout

On macOS, all 104 tests passed. They cover brute-force DP comparisons on small trees, input validation, baseline behavior, and pipeline integration. All seven methods ran successfully on a 12-tree pilot from the repository simulator (`k = 2, 3, 4`, 84 method runs). On two local empirical development trees, M1 and Ward both scored ARI 0.7553 for actin57 and 1.0000 for serpina36. The actin reference partition was unreachable by edge cuts on the input tree. Both empirical trees used `k = 4`, so variation in `k` was exercised in simulation.

| Path | Contents |
| --- | --- |
| `run_cluster.py` | Command-line entry point for clustering one tree |
| `treecut/` | Newick and tree utilities, exact dynamic program, and objective diagnostics |
| `benchmark/` | Simulator adapter, methods, scoring, runner, and summaries |
| `examples/` | Minimal runnable tree and case manifest |
| `tests/` | Automated checks |

OpenAI Codex assisted with the November 2026 code audit, benchmark integration, tests, and documentation.
