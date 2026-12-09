# Gene family simulator

It samples species and ancestral-family topologies, simulates gene duplication and loss, and evolves nucleotide sequences on the resulting gene tree.

| Path | Purpose |
| --- | --- |
| `build_gene_tree.py` | Random topology sampling and gene-lineage events. |
| `simulate_sample.py` | JC69 sequence evolution, candidate selection and per-tree output. |
| `run_simulation.py` | Controlled difficulty and tree-size experiments with measured sequence distances. |
| `simulation_config.json` | Parameters for a batch of simulated trees. |

## Prepared benchmark data

Each split contains 240 trees. For every `k` from 2 through 6, it has 15 easy, 15 medium and 15 hard trees. It also includes five trees per size condition at `k=4`. [Development set](../../data/simulated/development/) · [Test set](../../data/simulated/test/)

The split starting seeds are `20261201` and `20361201`, respectively. `benchmark_config_used.json` records the original settings. `k2_k4_config_used.json` records the settings used to add replicates 6–15 for `k=2`, `k=3` and `k=4`. `k5_k6_config_used.json` records the settings for `k=5` and `k=6`. The `manifest.tsv` lists all samples. Each sample folder contains `true_gene_tree.nwk` and `labels.tsv` with matching leaf IDs.

During packaging, the original leaf IDs were sorted, shuffled using the sample's relative folder as the seed, and renamed `gene_000001`, `gene_000002`, and so on in both files. Each tree was rooted next to `gene_000001`. The added samples record sequence margin and overlap. The legacy manifest columns `sequence_within_q90`, `sequence_between_q10`, and `late_duplications_by_family` are blank for those samples.

Run `python -m src.benchmark.run_benchmark` from the project root to save the q-DP assignments and cut branches for all 480 prepared trees. In [results/simulated_result](../../results/simulated_result/), each sample folder follows `k<k>/<experiment>/<condition>/<split>/rep_<number>/` and contains `clusters.csv` and `cut_edges.csv`.

## Generate a new batch

Set `output_folder` in [simulation_config.json](simulation_config.json) to a new directory. Run the generator from the repository root.

```bash
python -m src.simulation.run_simulation
```

The default run requests 225 difficulty trees and 45 size trees in a new raw batch, with 15 trees per combination of `k` and condition. The benchmark reads the prepared splits listed above. For a smaller run, set `replicates_per_cell` to 1. Change `seed_base` for an independent batch.

To regenerate an added batch of raw trees, use the corresponding saved settings file as `simulation_config.json` and set `output_folder` to a new directory.

A run produces two experiment series.

| Series | Conditions | Varying factor | Fixed factors |
| --- | --- | --- | --- |
| `difficulty` | k = 2, 3, 4, 5, 6 × easy, medium, hard | Family split ages and evolutionary rates on selected species branches | Late duplication rate 0.2, loss rate 0 |
| `size` | k = 4 × low, middle, high | Late duplication rate | Family split ages 1.25–1.40, species rate multipliers 1, loss rate 0 |

## Configuration parameters

| Parameter | Default | Effect |
| --- | --- | --- |
| `k_values` | 2, 3, 4, 5, 6 | Number of ancestral families in the difficulty series. |
| `replicates_per_cell` | 15 | Target number of accepted trees per k × condition in each series. |
| `seed_base` | 20261201 | Starting value for reproducible random sampling. |
| `species_count` | 6 | Number of tips in each sampled species tree. |
| `species_root_age` | 1.0 | Time from the species-tree root to the present. |
| `late_duplication_rate` | 0.2 | Gene duplication rate per lineage per unit of time in the difficulty series. It affects copy number and within-family topology. |
| `min_duplicated_families_by_k` | 2 → 2, 3 → 2, 4 → 3, 5 → 4, 6 → 4 | Minimum number of families with a late duplication in each difficulty sample. |
| `loss_rate` | 0 | Gene loss rate per lineage per unit of time. |
| `substitution_rate` | 0.3 | Baseline substitutions per site per unit of time. |
| `sequence_length` | 250 | Nucleotides in each simulated sequence. |
| `require_all_species_families` | true | Requires every family to appear in every species. |
| `max_attempts` | 300 | Maximum sampled candidates per accepted tree. |
| `max_events_per_attempt` | 100000 | Event-node cap for one candidate. |
| `stem_time` | 0.2 | Time before the oldest family split. |

### Difficulty condition settings

| Condition | `family_age_min/max` | `species_rate_multipliers` | Accepted sequence overlap | Accepted sequence margin |
| --- | ---: | --- | ---: | ---: |
| Easy | 1.50–1.80 | none | 0–0.03 | ≥ 0.03 |
| Medium | 1.18–1.38 | S03 × 2 | 0.02–0.65 | −0.06–0.05 |
| Hard | 1.04–1.12 | S03 × 3, S05 × 3 | 0.50–1.00 | ≤ −0.05 |

`family_age_min/max` sets the range for splits between ancestral families. Older splits generally produce greater sequence separation. `species_rate_multipliers` changes sequence branch lengths on the named species branches. The size series uses `size_experiment.k_values`, `family_age_min/max`, `species_rate_multipliers`, and `late_duplication_rates` (low 0.12, middle 0.35, high 0.70).

## Replicates and random seeds

For replicate number `r` (starting at 1), the generator assigns the starting seed as follows:

| Series | Starting seed |
| --- | --- |
| Difficulty | `seed_base + 10000 × k + (r − 1)` |
| Size | `seed_base + 10000 × k + (r − 1) + 1000000` |

Different replicate numbers use different starting seeds. Within a series, the same `k` and replicate number share a starting seed across conditions. This pairs the first candidate's sampled species and ancestral-family topologies. Condition settings then affect branch lengths and late duplication events. The generator continues sampling from the same random stream until a candidate meets that condition's selection criteria, so the final accepted gene trees can have different topologies or accepted attempt numbers. The `seed` and `accepted_attempt` fields in each generated `metadata.json` record these details. Reusing the same settings and seed with this version of the generator reproduces the same batch.

## Measurements

The generator compares every sequence pair using raw p-distance, the fraction of differing nucleotide positions.

| Measure | Definition | Role |
| --- | --- | --- |
| `sequence_overlap_fraction` | Fraction of between-family pairs at or below the 90th percentile of within-family sequence distances. | Difficulty selection and reported score. |
| `sequence_margin` | 10th percentile of between-family distances minus 90th percentile of within-family distances. | Difficulty selection. Positive values indicate greater separation. |
| `duplicated_families` | Number of families containing at least one late duplication. | Topology-diversity selection in the difficulty series. |

The **Accepted sequence margin** column in the difficulty table gives the allowed range for `sequence_margin`. For example, if the 90th percentile of within-family p-distances is 0.40 and the 10th percentile of between-family p-distances is 0.46, the margin is `0.46 − 0.40 = +0.06`. A positive margin means these two percentile cutoffs are separated. A negative margin means the between-family cutoff is below the within-family 90th percentile. These are distance differences, measured as fractions of sequence positions.

## Generated files

Sequences are evolved in memory for the distance filter. `true_gene_tree.nwk` and `labels.tsv` record the evaluation truth.

| Output | Contents |
| --- | --- |
| `benchmark_config_used.json` | Settings used for the batch. |
| `manifest.tsv` | Experiment, target `k`, condition, replicate and relative sample folder for each accepted tree. |
| `rep_*/true_gene_tree.nwk` | Ground-truth gene tree with branch lengths. |
| `rep_*/labels.tsv` | Ground-truth family for each gene. |
| `rep_*/metadata.json` | Seed, accepted attempt, gene and event counts, and sequence-distance measurements. |

## Sequence evolution model

Nucleotide substitutions along each gene-tree branch follow the Jukes–Cantor 1969 (JC69) model, which assigns equal frequencies to A, C, G, and T and equal rates to all substitutions between them. The implementation is in `simulate_sample.py`.

**Reference**

Jukes, T. H., & Cantor, C. R. (1969). Evolution of protein molecules. In H. N. Munro (Ed.), *Mammalian Protein Metabolism* (Vol. 3, pp. 21–132). Academic Press. [Original chapter PDF](https://evoluscope.fr/phylographe/biblio/JukesCantor1969.pdf).
