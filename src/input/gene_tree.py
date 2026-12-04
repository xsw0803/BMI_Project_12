'''
Read and write Newick trees and provide the operations used by clustering.

Pseudocode
    Check that the user-supplied path points to a readable tree file
    If the file or tree is invalid, print what the user needs to fix
    Read the Newick text and record each node, its parent and its branch length
    Check that the user tree has unique leaf names and finite, nonnegative branch lengths
    Write rooted trees by joining the Newick text of each node's children
    Collect the leaf names below each node by visiting children before parents
    Give gene groups numbers ordered by their first gene names
    Measure distances from each gene by visiting parents before children
    Remove unused branches and join branches through extra internal nodes
    Choose a root and build the standard Newick text from the leaves up
'''

import math
import os
from pathlib import Path


class Tree:
    # Store the node data shared by clustering and benchmarking.

    def __init__(self, names, parent, length, is_gene, genes):
        self.names = names
        self.parent = parent  # -1 for the root
        self.length = length  # incoming edge length, 0.0 for the root
        self.is_gene = is_gene
        self.genes = genes  # gene node IDs in Newick order
        self.gene_names = []
        for node in genes:
            self.gene_names.append(names[node])


def read_newick(path):
    text = Path(path).read_bytes().decode()
    return parse_newick(text)


def read_user_tree(path):
    # Check the path before opening the file.
    if os.path.isdir(path):
        print(f"'{path}' is a folder. Enter the path to a tree file.")
        return
    if not os.path.isfile(path):
        print(f"No file found at '{path}'.")
        return
    if not os.access(path, os.R_OK):
        print(f"Could not read '{path}'. Check the file permissions.")
        return

    # A replacement character marks text that could not be decoded.
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace").strip()
    if "\ufffd" in text:
        print("The tree file must be readable text.")
        return
    if not text:
        print("The tree file is empty.")
        return
    if text.count(";") != 1 or not text.endswith(";"):
        print("Enter a file containing one Newick tree ending with a semicolon.")
        return

    tree = parse_newick(text)
    if tree is None:
        print("Check the Newick format and give each branch a numeric length.")
        return

    # Each gene must have its own name to appear in the clustering output.
    if len(tree.gene_names) < 2:
        print("The tree must contain at least two genes.")
        return

    for name in tree.gene_names:
        if len(name.split()) != 1 or "'" in name or '"' in name:
            print("Each leaf needs a name without spaces or quotes.")
            return
    if len(set(tree.gene_names)) != len(tree.gene_names):
        print("Each leaf needs a unique name.")
        return

    for length in tree.length:
        if not math.isfinite(length) or length < 0:
            print("Branch lengths must be finite and nonnegative.")
            return

    return tree


def write_newick(root, path):
    # Build the text of each branch from the leaves back to the root.
    def branch_text(node):
        branches = []
        for child in node["children"]:
            text = branch_text(child)
            text += f":{child['length']:.12g}"
            branches.append(text)

        name = node["name"]
        if branches:
            return "(" + ",".join(branches) + ")" + name
        return name

    text = branch_text(root) + ";"
    with open(path, "w") as file:
        print(text, file=file)


def is_branch_number(text):
    # A branch length can use a decimal point and an optional exponent.
    parts = text.lower().split("e")
    if len(parts) > 2:
        return False

    number = parts[0]
    if number.startswith(("+", "-")):
        number = number[1:]
    if not number.replace(".", "", 1).isdecimal():
        return False

    if len(parts) == 2:
        exponent = parts[1]
        if exponent.startswith(("+", "-")):
            exponent = exponent[1:]
        if not exponent.isdecimal():
            return False

    return True


def parse_newick(text):
    # Read one well-formed Newick tree with unquoted names and branch lengths.
    parent = []
    names = []
    lengths = []
    is_gene = []
    genes = []
    # The stack holds the parents whose children are still being read
    stack = []
    node = None
    start = 0

    for end, char in enumerate(text):
        if char not in "(),;":
            continue

        # A subtree can only open where a new node is expected.
        if char == "(" and (node is not None or text[start:end].strip()):
            return
        if char in ",)" and not stack:
            return
        if char == ";" and stack:
            return

        if node is None:
            node = len(parent)
            if stack:
                parent.append(stack[-1])
            else:
                parent.append(-1)
            names.append("")
            lengths.append(0.0)
            leaf = char != "("
            is_gene.append(leaf)
            if leaf:
                genes.append(node)

        if char == "(":
            stack.append(node)
            node = None
        else:
            parts = text[start:end].split(":", 1)
            names[node] = parts[0].strip()
            # The root has no incoming branch. Check every other length before converting it.
            if node != 0:
                if len(parts) < 2:
                    return
                length = parts[1].strip()
                if not is_branch_number(length):
                    return
                lengths[node] = float(length)
            if char == ")":
                node = stack.pop()
            elif char == ";":
                break
            else:
                node = None
        start = end + 1

    return Tree(tuple(names), tuple(parent), tuple(lengths), tuple(is_gene), tuple(genes))


def adjacency(tree):
    # Map each node to its neighbours and their branch lengths and edge IDs.
    adj = {}
    for node in range(len(tree.parent)):
        adj[node] = {}
    
    for child in range(1, len(tree.parent)):
        parent = tree.parent[child]
        length = tree.length[child]
        # The child node is also the edge ID.
        adj[parent][child] = (length, child)
        adj[child][parent] = (length, child)
    
    return adj


def rooted(adj, root):
    # Return the children of each node and an order with children first.
    children = {root: []}
    order = []
    stack = [root]
    
    while stack:
        node = stack.pop()
        order.append(node)
        
        for neighbour in adj[node]:
            if neighbour not in children:
                length, edge = adj[node][neighbour]
                children[neighbour] = []
                children[node].append((neighbour, length, edge))
                stack.append(neighbour)
    
    order.reverse()
    
    return children, order


def genes_below(tree):
    # Gene names below each node in the Newick rooting (children have larger ids).
    below = []
    for node in range(len(tree.parent)):
        below.append(set())
    
    for node in range(len(tree.parent) - 1, -1, -1):
        if tree.is_gene[node]:
            below[node].add(tree.names[node])
        if node != 0:
            below[tree.parent[node]].update(below[node])
    return below


def label_components(tree, components):
    # Give each gene its group number, ordered by the first name in each group.
    group_numbers = {}
    for node in sorted(components, key=lambda node: tree.names[node]):
        group = components[node]
        if group not in group_numbers:
            group_numbers[group] = len(group_numbers) + 1
    labels = {}
    for node, group in components.items():
        labels[tree.names[node]] = group_numbers[group]
    return labels


def gene_distances(tree):
    # Reading and writing Newick only needs the standard library.
    import numpy as np

    # Path-length distance matrix between genes, in tree.genes order.
    adj = adjacency(tree)
    n_genes = len(tree.genes)
    distances = np.zeros((n_genes, n_genes))
    
    for row, gene in enumerate(tree.genes):
        children, order = rooted(adj, gene)
        distance = [0.0] * len(adj)
        # Visit parents first so their distances are ready for the children.
        order.reverse()
        for node in order:
            for branch in children[node]:
                child = branch[0]
                length = branch[1]
                distance[child] = distance[node] + length
        
        for column, other_gene in enumerate(tree.genes):
            distances[row, column] = distance[other_gene]
    
    return distances


def unrooted_newick(tree, root_index=None):
    # Write a standard Newick string and return the number of possible roots.
    # Trim unused ends and join branches through degree-two internal nodes.
    adj = adjacency(tree)
    join_branches = len(tree.genes) > 2  # Keep internal nodes on two-gene trees.
    changed = True
    
    while changed:
        changed = False
        
        for node in list(adj):
            if tree.is_gene[node]:
                continue
            
            neighbours = adj[node]
            if len(neighbours) <= 1:
                for neighbour in neighbours:
                    adj[neighbour].pop(node)
            elif len(neighbours) == 2 and join_branches:
                left, right = neighbours
                length = neighbours[left][0] + neighbours[right][0]
                adj[left].pop(node)
                adj[right].pop(node)
                # The joined branch only needs a length for Newick.
                adj[left][right] = (length, None)
                adj[right][left] = (length, None)
            else:
                continue
            adj.pop(node)
            changed = True

    # Pick the root used to write the string.
    internal = []
    
    for node in adj:
        if not tree.is_gene[node]:
            internal.append(node)
    
    internal.sort()
    if not internal:
        return tree.gene_names[0] + ";", 0
    if root_index is None:
        # Use the node next to the smallest gene ID as the standard root.
        first_gene = min(tree.genes, key=lambda node: tree.names[node])
        root = list(adj[first_gene])[0]
    else:
        root = internal[root_index % len(internal)]
    children, postorder = rooted(adj, root)

    # Each subtree string excludes the branch that leads to its parent.
    subtree_text = {}
    smallest_gene = {}
    for node in postorder:
        if not children[node]:
            subtree_text[node] = tree.names[node]
            smallest_gene[node] = tree.names[node]
            continue

        branches = []
        for child_branch in children[node]:
            child = child_branch[0]
            length = child_branch[1]
            branch = f"{subtree_text[child]}:{length}"
            branches.append((smallest_gene[child], branch))
        # Sorting by the first gene gives the same string for equivalent trees.
        branches.sort(key=lambda branch: branch[0])
        smallest_gene[node] = branches[0][0]
        pieces = []
        
        for entry in branches:
            pieces.append(entry[1])
        subtree_text[node] = "(" + ",".join(pieces) + ")"
    
    return subtree_text[root] + ";", len(internal)
