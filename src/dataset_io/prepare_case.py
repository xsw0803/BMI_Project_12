"""Prepare anonymous trees and matching labels for benchmark runs.

Pseudocode
    Sort and shuffle the gene IDs using the sample ID as the seed
    Give each gene a new ID and rename the tree leaves
    Check the reference labels and rename the same genes in the labels
    Return the tree in a common Newick form and keep the ID mapping
"""
import random

from src.dataset_io.case_manifest import check_same_genes, read_truth
from src.dataset_io.tree_io import read_newick, unrooted_newick


class PreparedCase:
    def __init__(self, case, newick, reference_labels, original_id_by_leaf):
        self.case = case
        self.newick = newick
        self.reference_labels = reference_labels
        self.original_id_by_leaf = original_id_by_leaf


def anonymous_tree(case):
    """Return a renamed tree and a source-to-anonymous ID map shared by paired trees."""
    tree = read_newick(case.tree_path)
    genes = sorted(tree.gene_names)
    # Paired trees use the same base ID and get the same names.
    random.Random(case.base_id).shuffle(genes)
    aliases = {gene: f"gene_{index:06d}" for index, gene in enumerate(genes, 1)}

    names = list(tree.names)
    for node in tree.genes:
        names[node] = aliases[names[node]]
    tree.names = tuple(names)
    return tree, aliases


def prepare_case(case):
    tree, aliases = anonymous_tree(case)
    truth = read_truth(case.truth_path, case.label_columns)
    check_same_genes(aliases, truth, "tree")
    if len(set(truth.values())) != case.k:
        raise ValueError("number of truth families differs from k")
    if not 1 <= case.k <= len(tree.genes):
        raise ValueError("k is outside the number of tree leaves")
    newick, _ = unrooted_newick(tree)
    reference_labels = {aliases[gene]: family for gene, family in truth.items()}
    original_ids = {alias: gene for gene, alias in aliases.items()}
    return PreparedCase(case, newick, reference_labels, original_ids)
