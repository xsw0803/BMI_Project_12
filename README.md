# Project 12: Phylogenetic Tree-Based Clustering

Given a gene tree and a target number of clusters `k`, our q-DP method finds the lowest-cost set of cuts that leaves at least two genes in each cluster.

## Run the project

Python 3.10 is the minimum supported version. Python 3.12 is recommended.

1. Open a terminal in the project folder containing `run_cluster.py`, `src/` and `data/`.
2. Install the dependencies once using your chosen Python environment.

   ```bash
   python -m pip install -r requirements.txt
   ```

3. Start the program from the same folder.

   ```bash
   python run_cluster.py
   ```

The program benchmarks six methods on 480 simulated trees and three biological gene trees. It announces each stage when it starts and prints the output paths when it finishes. For each prepared tree it also saves the clusters and cut branches found by our q-DP method. When the Newick file prompt appears, press **Enter** to finish with those results, or enter a file path to cluster your own tree.

## Cluster your own tree

Paste the absolute or project-relative path to your Newick file. Then enter the number of clusters at the next prompt. The path below represents a file supplied by the person running the program.

```text
Your newick file path (Enter to skip): /path/to/my_gene_tree.nwk
Number of clusters (k): 3
Results written to results/user_tree/tree_k3.
```

The file should contain one tree ending with a semicolon, with unique unquoted leaf names without spaces and finite, nonnegative branch lengths. If a file cannot be read or a tree cannot be split into the requested number of groups, the program explains the problem and prompts you again.

## Read the results

The development and test splits each contain 15 easy, 15 medium and 15 hard trees for every `k` from 2 to 6, plus 15 trees from the size experiment at `k=4`.

| Output | What to look for |
| --- | --- |
| `results/benchmark/benchmark_overview.csv` | Start here for a comparison on the 240 simulated test trees. The project method is labelled **Our method (q-DP)**. |
| `results/benchmark/simulated_benchmark/` | The simulated benchmark detail and summary CSVs, plus difficulty reports in `k2/` through `k6/`. |
| `results/simulated_result/` | The q-DP `clusters.csv` and `cut_edges.csv` for every simulated tree, organised by `k`, experiment, condition, split and replicate. |
| `results/benchmark/simulated_sensitivity/` | The separate minimum cluster size comparison on the same 480 trees. Run the sensitivity command below to regenerate it. |
| `results/biological_validation/biological_benchmark.csv` | Runtime, precision, recall and ARI for each method on each biological dataset. |
| `results/biological_validation/<dataset>/` | The q-DP assignments in `clusters.csv` and the cut branches in `cut_edges.csv`. |
| `results/user_tree/tree_k<k>/` | Gene assignments and cut branches for a tree supplied at the prompt. |

Score tables are sorted from highest to lowest ARI, with missing scores at the end. Runtime is in milliseconds. Precision and recall are percentages, and ARI uses its original scale. The overview and grouped reports show median runtime and mean scores for successful runs, to two decimal places.

For example, `results/simulated_result/k6/difficulty/hard/test/rep_015/` contains the two CSV files for test replicate 15 in the hard `k=6` condition. Running the program again replaces the generated CSV files at the same paths.

The ARI overview covers all 240 test trees. The difficulty figure covers the 225 test trees from the easy, medium and hard conditions across `k=2` through `k=6`. [ARI overview](results/benchmark/ari_overview.png) · [ARI by difficulty](results/benchmark/ari_by_difficulty.png)

## Run an analysis separately

| Task | Command from the project folder |
| --- | --- |
| Run the simulated benchmark | `python -m src.benchmark.run_benchmark` |
| Run biological clustering and the biological benchmark | `python -m src.benchmark.run_biological_validation` |
| Compare minimum cluster sizes of one and two for q-DP | `python -m src.benchmark.run_sensitivity` |

## Biological validation

The three datasets evaluate whether the clustering methods recover reference paralogous groups from gene trees inferred from empirical coding sequences (CDS). The clustering input is `gene_tree.nwk` and the specified `k`. The benchmark uses `truth.tsv` to score the predicted groups.

| Dataset | Species | Leaves | `k` | Reference groups |
| --- | ---: | ---: | ---: | --- |
| Actin | 12 | 57 | 4 | ACTA1 (17), ACTA2 (13), ACTB (14), ACTC1 (13) |
| SERPINA | 8 | 36 | 4 | SERPINA1 (12), SERPINA3 (8), SERPINA5 (8), SERPINA6 (8) |
| Tubulin | 6 | 12 | 2 | TUBB2A (6), TUBB2B (6) |

`data/biological_validation/cases.tsv` lists the dataset ID, `k`, and the paths to the tree and reference labels relative to the case list. Each dataset folder contains `gene_tree.nwk` and `truth.tsv` for the benchmark. The `source/` subfolder holds the selected CDS, the alignment and metadata keyed by the same leaf IDs.

### Sequence sources and tree inference

- **Actin.** CDS records and group labels are based on NCBI gene assignments. The metadata records the species, NCBI Gene ID, and transcript accession with CDS coordinates. [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)
- **SERPINA.** CDS records are from Bat1KImmune TOGA query codon alignments, with alignment gaps removed and masked bases represented as `N`. The reference labels are the TOGA-projected human paralog groups in the metadata field `proposed_group`. [Bat1KImmune](https://genome.senckenberg.de/download/Bat1KImmune/)
- **Tubulin.** The selected NCBI RefSeq CDS comprise one TUBB2A and one TUBB2B record per species. The metadata records both transcript and protein accessions. [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/)

The supplied MAFFT alignments contain 1,134 columns for actin, 1,302 for SERPINA and 1,338 for tubulin. The gene trees were inferred using IQ-TREE 3.1.4 with ModelFinder, 1,000 ultrafast bootstrap replicates, and seed `832621`. The selected models were `TIM2+F+I+G4`, `TIM3+F+I+G4` and `TN+F+I+G4`, respectively. To rerun inference, run this command from the chosen dataset directory.

```bash
iqtree3 -s source/alignment.fasta --seqtype DNA -m MFP -B 1000 -T AUTO --seed 832621 --prefix rebuilt
```

## Code and data

| Path | Purpose |
| --- | --- |
| `run_cluster.py` | Runs both benchmarks, then prompts for an optional Newick file and `k`. |
| `src/input/` | Reads and validates Newick trees and provides shared tree operations. |
| `src/tree_clustering/` | Defines the q-DP objective, computes costs with forward DP and recovers the cuts by backtracking. |
| `src/benchmark/` | Runs the methods, scores the partitions and writes the CSV reports. |
| `src/simulation/` | Contains the code and settings used to generate simulated trees. |
| `data/simulated/` | Contains the two prepared datasets that the benchmark reads. Each split includes a manifest, trees and reference family labels. |
| `data/biological_validation/` | Contains the three biological gene trees, their reference groups and source records. |

See the parameter, seed and output descriptions in the [simulation README](src/simulation/README.md).
