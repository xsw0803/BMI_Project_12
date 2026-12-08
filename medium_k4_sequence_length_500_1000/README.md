# Medium difficulty at 500 and 1,000 nt

This supplemental experiment uses the [integration-pipeline simulator and benchmark](https://github.com/xsw0803/BMI_Project_12/tree/0d1ff8e560861ab5dea0efaa2c35099c7e9cb482) with `k = 4` and the upstream `medium` settings. There are three accepted replicates per sequence length. Both lengths use starting seeds 20301208, 20301209, and 20301210. The sequence-distance filter can accept different attempts and different trees at each length.

- [Manifest](manifest.tsv) lists all six samples. Each sample contains the accepted sequences in FASTA, the simulated true gene tree, the reference family labels, and per-replicate metadata. Each length has its own simulator configuration.
- [Benchmark summary](benchmark/benchmark_summary.csv) groups by sequence length and method. [Benchmark runs](benchmark/benchmark_runs.csv) contains one row per method and sample. All 36 runs returned partitions with matching gene labels.
- [Environment](benchmark/environment.json) records the Python and package versions used.

The six clustering methods receive the simulated true gene trees and `k`. The sequence length changes the data used for the medium-difficulty acceptance filter. The FASTA files contain the accepted sequences, which can also be used in a separate tree-inference analysis.

## Reproduce

Check out the linked integration-pipeline revision and install its `requirements.txt`. From its root, put that checkout on `PYTHONPATH` and run [run_experiment.py](run_experiment.py), using a new output directory. For example, in PowerShell, adjust the path to the script for your main checkout.

```powershell
$env:PYTHONPATH = (Get-Location).Path
python ../main/medium_k4_sequence_length_500_1000/run_experiment.py --output ./supplemental_run
```
