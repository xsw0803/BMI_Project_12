'''
Compare the minimum cluster size settings for q-DP.

Run from the project root
    python -m src.benchmark.run_sensitivity

Pseudocode
    use q-DP from the benchmark with a minimum group size of 2
    add the same solver with a minimum group size of 1
    run both settings on the prepared development and test trees
    write the comparison tables with the simulated_sensitivity prefix
'''

from src.benchmark.methods import METHODS
from src.benchmark.run_benchmark import main
from src.tree_clustering.dp import solve

# A minimum size of 1 allows groups containing a single gene.
SENSITIVITY_METHODS = {
    "q_dp_min2": METHODS["q_dp_min2"],
    "q_dp_min1": (solve, 1),
}


if __name__ == "__main__":
    main(methods=SENSITIVITY_METHODS, result_name="simulated_sensitivity")
