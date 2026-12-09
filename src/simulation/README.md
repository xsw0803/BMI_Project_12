# Gene family simulator

The simulator samples species and family trees, simulates gene duplication and loss, and evolves nucleotide sequences with JC69. Sequence p-distance is used to filter trees by difficulty.

| File | Purpose |
| --- | --- |
| `build_gene_tree.py` | Sample topologies and grow gene lineages. |
| `simulate_sample.py` | Evolve sequences, select candidates and save trees. |
| `run_simulation.py` | Run the difficulty and size experiments. |
| `simulation_config.json` | Set the parameters for each batch. |

## Prepared data

Each split has 240 trees. The difficulty experiment has 225 trees with `k=2–6`, three difficulty levels and 15 replicates per combination. The size experiment has 15 trees with `k=4` and five replicates per duplication rate. [Development](../../data/simulated/development/) · [Test](../../data/simulated/test/)

The starting seeds are `20261201` for development and `20361201` for test. `benchmark_config_used.json` records the original settings. `k2_k4_config_used.json` covers added replicates 6–15 for `k=2–4`. `k5_k6_config_used.json` covers `k=5–6`.

The prepared trees and labels share numbered leaf IDs. The raw IDs were sorted and shuffled using the sample folder path relative to its split as the seed. The root is next to `gene_000001`.

Run `python -m src.benchmark.run_benchmark` to score the 480 prepared trees and save `clusters.csv` and `cut_edges.csv` under [results/simulated_result](../../results/simulated_result/). The folder pattern is `k<k>/<experiment>/<condition>/<split>/rep_<number>/`.

## Generate trees

Set `output_folder` to a new directory in [simulation_config.json](simulation_config.json). Run the generator from the project root.

```bash
python -m src.simulation.run_simulation
```

The defaults request 15 replicates per condition and `k`, giving 225 difficulty trees and 45 size trees per batch. Set `replicates_per_cell` to 1 for a small run. To repeat an added batch, use its saved settings and set a new `output_folder`.

### Benchmark new trees

1. Generate a batch with `output_folder` set to `data/simulated_new/development`.
2. Change `seed_base` and generate another batch in `data/simulated_new/test`.
3. Run the benchmark on the new splits.

```bash
python -c "from src.benchmark.run_benchmark import main; main(data_folder='data/simulated_new', output_folder='results_new/benchmark')"
```

The score tables go in `results_new/benchmark/`. The q-DP results go in `results_new/simulated_result/`.

## Settings

| Parameter | Default | Meaning |
| --- | --- | --- |
| `k_values` | 2, 3, 4, 5, 6 | Number of ancestral families in the difficulty experiment. |
| `replicates_per_cell` | 15 | Target trees per `k` and condition. |
| `seed_base` | 20261201 | Starting seed. |
| `species_count` | 6 | Number of species. |
| `species_root_age` | 1.0 | Age of the species-tree root. |
| `late_duplication_rate` | 0.2 | Duplication rate in the difficulty experiment. |
| `min_duplicated_families_by_k` | 2→2, 3→2, 4→3, 5→4, 6→4 | Minimum families with a late duplication. |
| `loss_rate` | 0 | Gene loss rate. |
| `substitution_rate` | 0.3 | Substitution rate per site. |
| `sequence_length` | 250 | Nucleotides per sequence. |
| `require_all_species_families` | true | Keep every family in every species. |
| `max_attempts` | 300 | Maximum attempts per replicate. |
| `max_events_per_attempt` | 100000 | Event-node limit per candidate. |
| `stem_time` | 0.2 | Time before the oldest family split. |

The size experiment fixes `k=4` and family split ages at 1.25–1.40. It uses duplication rates 0.12, 0.35 and 0.70.

### Difficulty filters

| Level | Family split age | Species rate multipliers | Overlap | Margin |
| --- | ---: | --- | ---: | ---: |
| Easy | 1.50–1.80 | — | 0–0.03 | ≥ 0.03 |
| Medium | 1.18–1.38 | S03 × 2 | 0.02–0.65 | −0.06–0.05 |
| Hard | 1.04–1.12 | S03 × 3, S05 × 3 | 0.50–1.00 | ≤ −0.05 |

P-distance is the fraction of differing bases. Overlap is the fraction of between-family distances at or below the 90th percentile of within-family distances. Margin is the 10th percentile of between-family distances minus that within-family cutoff.

### Seeds

Replicate `r` starts at `seed_base + 10000 × k + r − 1`, with `r` starting at 1. The size experiment adds `1000000`. Conditions use the same starting seed for a given `k` and replicate. Each condition keeps its first acceptable tree.

## Generated files

| File | Contents |
| --- | --- |
| `benchmark_config_used.json` | Settings used for the batch. |
| `manifest.tsv` | Experiment, `k`, condition, replicate and sample folder. |
| `true_gene_tree.nwk` | Gene tree used as clustering input. |
| `labels.tsv` | Reference family for each leaf, used for scoring. |
| `metadata.json` | Seed, accepted attempt, event counts and distance measures. |

JC69 uses equal base frequencies and equal substitution rates. [Jukes and Cantor (1969)](https://evoluscope.fr/phylographe/biblio/JukesCantor1969.pdf)
