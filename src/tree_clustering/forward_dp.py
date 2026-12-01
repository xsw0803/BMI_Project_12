'''
Fill the DP cost tables and save the choices needed for backtracking.

Each state (j, a, n) tracks finished groups, open genes, and the final group size.

Pseudocode
    function FORWARD_DP(tree, root, k, m, sizes, factors):
        for node in children-first order:
            D <- table filled with INF
            D[0, genes at node, n] <- 0 for each n in sizes
            for child, length, edge in children of node:
                C <- cost table of child
                options[j, a, n] <- C[j, a, n] + length * factors[a, n] for each finite child state
                for j from 0 through k - 2:
                    s <- cheapest legal closing size at C[j, s, s]
                    for n in sizes:
                        if s exists and C[j, s, s] < options[j + 1, 0, n]:
                            options[j + 1, 0, n] <- C[j, s, s]
                            record cut and size s
                D, picks <- MERGE(D, options, k, m, genes outside this merge)
                save the picks, cuts and sizes together in steps[node]
            table[node] <- D

        n <- cheapest size at table[root][k - 1, n, n]
        if table[root][k - 1, n, n] is INF:
            return None
        return n, table[root][k - 1, n, n], steps

    function MERGE(parent, child, k, m, outside):
        merged <- table filled with INF
        for each parent state (jp, ap, n) and child state (jc, ac, n):
            j, a <- jp + jc, ap + ac
            available <- outside - (k - 1 - j) * m
            if j < k and 0 <= n - a <= available:
                candidate <- parent[jp, ap, n] + child[jc, ac, n]
                if candidate < merged[j, a, n]:
                    merged[j, a, n] <- candidate
                    picks[j, a, n] <- (jc, ac)
        return merged, picks
'''

import math

import numpy as np

from src.input.gene_tree import adjacency, rooted

INF = math.inf  # Unreachable DP states start with infinite cost.

def forward_dp(tree, root, k, min_size, final_sizes, factors):
    # Fill the tables from the leaves up and choose a legal root state.
    n_genes = len(tree.genes)
    size_count = len(final_sizes)
    max_size = int(final_sizes[-1])
    children, postorder = rooted(adjacency(tree), root)

    # Keep costs until the parent uses them and keep choices for backtracking.
    tables = {}
    steps = {}

    for node in postorder:
        # Before adding any children, only this node can contribute a gene.
        gene_count = int(tree.is_gene[node])
        table = np.full((k, gene_count + 1, size_count), INF)
        table[0, gene_count] = 0.0
        steps[node] = []

        for child, length, edge in children[node]:
            child_table = tables.pop(child)
            child_gene_count = len(child_table[0]) - 1

            # Keeping the edge adds its length times the factor for each state.
            options = child_table + length * factors[:child_gene_count + 1]

            # Cutting a branch closes the child's open cluster at its final size.
            cut = np.zeros((k, size_count), bool)
            cut_sizes = []
            max_child_size = min(max_size, child_gene_count)

            for finished in range(min(k - 1, child_gene_count // min_size)):
                size, cut_cost = best_closed_group(child_table[finished], min_size, max_child_size)
                cut_sizes.append(size)
                if size == 0:
                    continue

                # A cut closes one more group and passes zero genes to the parent.
                keep_costs = options[finished + 1, 0]
                better = cut_cost < keep_costs
                keep_costs[better] = cut_cost
                cut[finished + 1] = better

            table, pick_j, pick_a = merge_tables(table, options, min_size, final_sizes, n_genes)
            steps[node].append((child, edge, pick_j, pick_a, cut, cut_sizes))

        tables[node] = table

    # The open cluster at the root is the last of the k clusters.
    root_size, cost = best_closed_group(tables[root][k - 1], min_size, max_size)

    if not math.isfinite(cost):
        return

    return root_size, float(cost), steps


def merge_tables(parent, child, min_size, final_sizes, n_genes):
    # Find the cheapest way to combine a parent table with its child options.
    # The open-gene dimension starts at zero, so its length is the gene count plus one.
    k = len(parent)
    parent_genes = len(parent[0]) - 1
    child_genes = len(child[0]) - 1
    inside = parent_genes + child_genes
    outside = n_genes - inside

    # All three tables use (finished groups, open genes, final-size column).
    table_size = (k, inside + 1, len(final_sizes))
    costs = np.full(table_size, INF)
    pick_finished = np.zeros(table_size, np.int16)
    pick_open = np.zeros(table_size, np.int16)

    # Loop over the smaller side and add the larger side in one operation.
    loop_over_child = child_genes <= parent_genes

    # Reserve one open group and count how many finished groups must already fit inside.
    min_finished = max(0, k - 1 - outside // min_size)
    max_open = int(final_sizes[-1])

    for parent_finished in range(min(k - 1, parent_genes // min_size) + 1):
        # Any genes left after the finished groups can belong to the open group.
        parent_open_limit = min(max_open, parent_genes - parent_finished * min_size)
        parent_rows = parent[parent_finished, :parent_open_limit + 1]

        if parent_rows.min() == INF:
            continue

        first = max(0, min_finished - parent_finished)
        last = min(k - 1 - parent_finished, child_genes // min_size)

        for child_finished in range(first, last + 1):
            child_open_limit = min(max_open, child_genes - child_finished * min_size)
            child_rows = child[child_finished, :child_open_limit + 1]

            if child_rows.min() == INF:
                continue

            if loop_over_child:
                fixed_rows, other_rows = child_rows, parent_rows
            else:
                fixed_rows, other_rows = parent_rows, child_rows

            finished = parent_finished + child_finished

            for open_size, fixed_row in enumerate(fixed_rows):
                # The fixed side shifts the result by the genes it contributes.
                end = min(open_size + len(other_rows), max_open + 1)
                candidate = other_rows[:end - open_size] + fixed_row
                current = costs[finished, open_size:end]

                # Keep the first choice when costs tie.
                better = candidate < current

                # Save the cost and the child's two counts for backtracking.
                current[better] = candidate[better]
                chosen_finished = pick_finished[finished, open_size:end]
                chosen_finished[better] = child_finished
                chosen_open = pick_open[finished, open_size:end]

                if loop_over_child:
                    chosen_open[better] = open_size
                else:
                    # Here the improved row numbers give the child's open sizes.
                    chosen_open[better] = np.nonzero(better)[0]

    # Reserve enough outside genes for the groups still to be formed.
    max_finished = min(k - 1, inside // min_size)

    for finished in range(min_finished, max_finished + 1):
        available = outside - (k - 1 - finished) * min_size

        for open_size in range(min(inside, max_open) + 1):
            # A final size can use the open genes plus at most the available genes.
            first_column = max(0, open_size - min_size)
            after_last_column = max(0, open_size + available - min_size + 1)
            costs[finished, open_size, :first_column] = INF
            costs[finished, open_size, after_last_column:] = INF

    return costs, pick_finished, pick_open


def best_closed_group(costs, min_size, max_size):
    # Find the cheapest size where all genes in the group are present.
    best_size = 0
    best_cost = INF

    # Try only states whose open and final sizes are equal.
    for size in range(min_size, max_size + 1):
        cost = costs[size, size - min_size]
        if cost < best_cost:
            best_size = size
            best_cost = cost

    return best_size, best_cost
