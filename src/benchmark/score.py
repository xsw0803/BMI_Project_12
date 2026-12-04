'''
Score the predicted gene groups against the reference families.

Pseudocode
    function label_metrics(prediction, truth):
        if the gene sets differ:
            return None
        for gene in truth:
            append its predicted and reference labels in the same order
            count it in its predicted group, reference family and label pair
        predicted_pairs <- sum of size * (size - 1) / 2 over predicted groups
        reference_pairs <- apply the same count to reference families
        shared_pairs <- apply the same count to groups with both labels in common
        start with precision and recall undefined
        if predicted_pairs > 0:
            precision <- shared_pairs / predicted_pairs
        if reference_pairs > 0:
            recall <- shared_pairs / reference_pairs
        calculate ARI from the aligned labels
        count predicted groups of size 1
        return the scores and single-gene group count
'''

import math

from sklearn.metrics import adjusted_rand_score


def label_metrics(prediction, truth):
    # Both dictionaries must cover the same genes.
    if set(prediction) != set(truth):
        return None

    # ARI needs both lists in the same gene order.
    predicted_labels = []
    reference_labels = []

    # Store the number of genes in each predicted, reference, and shared group.
    predicted_sizes = {}
    reference_sizes = {}
    shared_sizes = {}

    for gene in truth:
        predicted_group = str(prediction[gene])
        reference_group = str(truth[gene])
        predicted_labels.append(predicted_group)
        reference_labels.append(reference_group)

        # A group's count starts at zero the first time it appears.
        predicted_sizes[predicted_group] = predicted_sizes.get(predicted_group, 0) + 1
        reference_sizes[reference_group] = reference_sizes.get(reference_group, 0) + 1

        # Genes in the same group in both lists share this pair of labels.
        shared_group = (predicted_group, reference_group)
        shared_sizes[shared_group] = shared_sizes.get(shared_group, 0) + 1

    # Shared pairs are together in both the prediction and the reference.
    shared_pairs = count_pairs(shared_sizes.values())
    predicted_pairs = count_pairs(predicted_sizes.values())
    reference_pairs = count_pairs(reference_sizes.values())

    # A rate stays undefined when its denominator has zero pairs.
    precision = math.nan
    recall = math.nan

    # Precision asks what fraction of the predicted pairs are correct.
    if predicted_pairs:
        precision = shared_pairs / predicted_pairs

    # Recall asks what fraction of the reference pairs were recovered.
    if reference_pairs:
        recall = shared_pairs / reference_pairs

    # Track single-gene groups for the minimum-size comparison.
    single_gene_cluster_count = 0
    for size in predicted_sizes.values():
        if size == 1:
            single_gene_cluster_count += 1

    # ARI compares the two partitions and adjusts for chance agreement.
    return {
        "ari": float(adjusted_rand_score(reference_labels, predicted_labels)),
        "pair_precision": precision,
        "pair_recall": recall,
        "single_gene_cluster_count": single_gene_cluster_count,
    }


def count_pairs(group_sizes):
    pairs = 0

    # Each gene has size - 1 partners. Dividing by two counts each pair once.
    for size in group_sizes:
        pairs += size * (size - 1) // 2

    return pairs
