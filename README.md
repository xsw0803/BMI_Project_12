# Project 12: Phylogenetic Tree-Based Clustering

Our q-DP method cuts a gene tree into `k` connected clusters with at least two genes each. It minimises the sum of cluster costs. Each cluster cost is the sum of pairwise tree distances divided by the cluster size, counting each pair once.

## Project structure

| Folder | Contents |
| --- | --- |
| `src/` | Newick input, clustering, benchmarking and simulation. |
| `data/` | Simulated and biological trees with reference labels. |
| `results/` | Scores, gene assignments and cut branches. |

For simulation settings and new batches, see the [Simulation README](src/simulation/README.md).

## Run

Use Python 3.10 or later. Python 3.12 is recommended. Run these commands from the project root.

```bash
python -m pip install -r requirements.txt
python run_cluster.py
```

Enter an absolute or project-relative Newick path and `k`. Press Enter at the file prompt to skip the tree. At the benchmark prompt, enter `y` to run both benchmarks, or press Enter or type `n` to finish.

```text
Your newick file path (Enter to skip): /path/to/my_gene_tree.nwk
Number of clusters (k): 3
Results written to results/user_tree/tree_k3_run_001.
Run the simulated benchmark and biological validation? (y/N): n
```

Supply one tree ending in `;`. Leaf names must be unique and contain no spaces or quotes. Non-root branch lengths must be finite and nonnegative. For `N` genes, `k` must be an integer from 1 to `floor(N/2)`. A valid cut also depends on the tree topology.

## Benchmark data

The benchmarks compare six methods on 480 simulated trees and three biological trees. Each simulated split has 240 trees.

| Experiment | Conditions | Trees per split |
| --- | --- | ---: |
| Difficulty | `k=2–6`, easy, medium and hard, 15 per combination | 225 |
| Size | `k=4`, duplication rates 0.12, 0.35 and 0.70, five per rate | 15 |

Sequence p-distance is used to select simulated trees. The benchmark clusters Newick trees and uses simulated `labels.tsv` and biological `truth.tsv` for scoring.

## Results

| Path | Contents |
| --- | --- |
| `results/benchmark/benchmark_overview.csv` | Six methods on 240 simulated test trees. Our method is labelled **Our method (q-DP)**. |
| `results/benchmark/simulated_benchmark/` | Per-tree scores, summaries and difficulty tables by `k`. |
| `results/benchmark/simulated_sensitivity/` | q-DP with minimum cluster sizes of one and two. |
| `results/simulated_result/` | One q-DP result per simulated tree, grouped by `k`, experiment, condition, split and replicate. |
| `results/biological_validation/` | `biological_benchmark.csv` and q-DP results by dataset. |
| `results/user_tree/tree_k<k>_run_<number>/` | Each successful custom run gets a new folder. |

Each q-DP result contains `clusters.csv` and `cut_edges.csv`. Cut lengths keep their input precision. Benchmark reruns replace the existing files.

Score tables rank by ARI and report runtime in ms, precision and recall in percent, and ARI. Summaries use median runtime and mean scores from successful runs, to two decimals. Per-tree records have `status`. Simulated summaries also have `success_rate`.

The overview uses all 240 test trees. The difficulty figure uses 225. [ARI overview](results/benchmark/ari_overview.png) · [ARI by difficulty](results/benchmark/ari_by_difficulty.png)

## Run one analysis

| Analysis | Command |
| --- | --- |
| Simulated benchmark and q-DP results | `python -m src.benchmark.run_benchmark` |
| Biological benchmark and q-DP results | `python -m src.benchmark.run_biological_validation` |
| Minimum cluster size comparison | `python -m src.benchmark.run_sensitivity` |

## Biological validation

| Dataset | Species | Genes | `k` | Reference groups |
| --- | ---: | ---: | ---: | --- |
| Actin | 12 | 57 | 4 | ACTA1 (17), ACTA2 (13), ACTB (14), ACTC1 (13) |
| SERPINA | 8 | 36 | 4 | SERPINA1 (12), SERPINA3 (8), SERPINA5 (8), SERPINA6 (8) |
| Tubulin | 6 | 12 | 2 | TUBB2A (6), TUBB2B (6) |

`data/biological_validation/cases.tsv` lists the trees, labels and target `k`. Each dataset's `source/` folder contains the selected CDS, MAFFT alignment and leaf metadata. Actin and tubulin use NCBI records. SERPINA uses Bat1KImmune TOGA annotations. [NCBI](https://www.ncbi.nlm.nih.gov/datasets/) · [Bat1KImmune](https://genome.senckenberg.de/download/Bat1KImmune/)

The trees were inferred with IQ-TREE 3.1.4 using 1,000 ultrafast bootstraps. The selected models for actin, SERPINA and tubulin were `TIM2+F+I+G4`, `TIM3+F+I+G4` and `TN+F+I+G4`. Run this command from a dataset folder to repeat inference.

```bash
iqtree3 -s source/alignment.fasta --seqtype DNA -m MFP -B 1000 -T AUTO --seed 832621 --prefix rebuilt
```
