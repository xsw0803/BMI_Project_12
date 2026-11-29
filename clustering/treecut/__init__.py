"""treecut: exact k-cluster edge-cut partition of a gene tree (Project 12)."""
from treecut.dp import Partition, solve
from treecut.tree_io import Tree, parse_newick, read_newick

__version__ = "0.1.0"
__all__ = ["Partition", "Tree", "parse_newick", "read_newick", "solve", "__version__"]
