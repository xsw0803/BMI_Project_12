# BMI3 ICA Project 12

**Phylogenetic tree-based clustering of paralogous gene families**

This project takes a branch-length Newick tree and a specified number of clusters, `k`, and assigns each gene leaf to one cluster. The simulator generates trees and known family assignments to evaluate how well the clustering recovers them.

| Component | Entry point |
| --- | --- |
| Clustering and evaluation | [Setup, runnable example, algorithm and benchmark guide](clustering/README.md) |
| Gene family simulation | [Simulator and benchmark generation guide](simulator/README.md) |

For a quick check, follow the four-gene example in the clustering guide. For a small integration run, generate one replicate per simulator condition and import its manifest using the clustering guide.
