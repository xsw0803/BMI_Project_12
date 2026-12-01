'''
Recover the cut edges and gene groups from the saved DP choices.

Pseudocode
    function BACKTRACK(root, k, root_size, steps):
        stack <- [(root, k - 1, root_size, root_size, 0)]
        while stack is not empty:
            node, j, a, n, group <- pop(stack)
            for each saved child merge in reverse order:
                jc, ac <- child choice for state (j, a, n)
                if this edge was cut:
                    s <- recorded size of the detached group
                    save edge and push (child, jc - 1, s, s, number of cuts)
                else:
                    push (child, jc, ac, n, group)
                j, a <- j - jc, a - ac
            if node is a gene:
                assign node to group
        return groups, sorted cuts
'''


def backtrack(tree, root, k, min_size, root_size, steps):
    # Use the saved choices to recover the cuts and connected components.
    comp_of = {}
    cut_edges = []

    # Each stack entry holds a node, its state (j, a, n), and its group ID.
    stack = [(root, k - 1, root_size, root_size, 0)]

    while stack:
        node, j, a, n, comp = stack.pop()

        # Column zero represents a group of size min_size.
        column = n - min_size
        node_steps = steps[node]

        # Undo the child merges in the opposite order to the forward pass.
        for step_index in range(len(node_steps) - 1, -1, -1):
            child, edge, pick_finished, pick_open, cut, cut_sizes = node_steps[step_index]
            child_finished = int(pick_finished[j, a, column])
            child_open = int(pick_open[j, a, column])

            if child_open == 0 and cut[child_finished, column]:
                # Undo the extra finished group. This cut gives the child a new group ID.
                child_finished_before_cut = child_finished - 1
                size = int(cut_sizes[child_finished_before_cut])
                cut_edges.append(edge)
                stack.append((child, child_finished_before_cut, size, size, len(cut_edges)))
            else:
                stack.append((child, child_finished, child_open, n, comp))

            # Remove this child's contribution to recover the previous parent state.
            j -= child_finished
            a -= child_open

        if tree.is_gene[node]:
            comp_of[node] = comp

    return comp_of, sorted(cut_edges)
