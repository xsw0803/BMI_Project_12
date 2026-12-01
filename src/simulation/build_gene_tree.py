'''
Build one simulated gene tree from species and ancestral family splits.

Pseudocode
    sample and sort split ages for species and ancestral families
    at each split age, join two randomly chosen lineages
    start the gene tree before the oldest family split
    for each ancestral family branch:
        if the branch divides into older family lineages:
            add an early duplication and follow both descendants
        else:
            follow copies of this family through the species tree
            for each copy:
                on species branches below the root, sample the next event time
                if a loss happens before the end of the branch:
                    drop this copy
                else if a duplication happens first:
                    follow both copies on the same branch
                else if the species splits:
                    follow one copy in each descendant species
                else:
                    keep the gene as a leaf
    stop early if the candidate reaches the configured node limit
    prune lineages with no surviving leaves
    collapse nodes with one child and add the two branch lengths
    return the surviving gene tree
'''


def random_tree(names, ages, rng, parent_prefix=""):
    # Each tip starts as an independent lineage at the present.
    branches = []
    for name in names:
        branches.append({
            "name": name,
            "age": 0.0,
            "children": [],
        })

    # Replace two lineages with their common parent at each split.
    for number, age in enumerate(ages, 1):
        first, second = rng.sample(branches, 2)
        branches.remove(first)
        branches.remove(second)

        name = ""
        if parent_prefix:
            name = f"{parent_prefix}{number:02d}"
        branches.append({
            "name": name,
            "age": age,
            "children": [first, second],
        })

    return branches[0]


def sample_topologies(cfg, species_names, family_names, rng):
    # Fix the age of the oldest species split and sample the others below it.
    root_age = cfg["species_root_age"]
    species_ages = []
    for draw in range(len(species_names) - 2):
        species_ages.append(rng.uniform(0.01 * root_age, 0.99 * root_age))
    species_ages.sort()
    species_ages.append(root_age)

    species = random_tree(species_names, species_ages, rng, parent_prefix="N")

    # The settings place the ancestral family splits before the species splits.
    family_ages = []
    for draw in range(len(family_names) - 1):
        family_ages.append(rng.uniform(cfg["family_age_min"], cfg["family_age_max"]))
    family_ages.sort()

    families = random_tree(family_names, family_ages, rng)

    return species, families


def add_gene_node(state, age, event, parent=None, family=None, species=None, multiplier=1.0):
    # Stop a candidate if repeated duplications make it too large.
    state["node_count"] += 1
    if state["node_count"] > state["event_limit"]:
        return

    # The edge length combines elapsed time and the substitution rate.
    duration = 0.0
    if parent is not None:
        duration = parent["age"] - age

    length = max(0.0, duration) * state["config"]["substitution_rate"] * multiplier
    node = {
        "age": age,
        "event": event,
        "family": family,
        "species": species,
        "length": length,
        "children": [],
        "name": "",
    }

    if parent is not None:
        parent["children"].append(node)

    if event == "late_duplication":
        state["late_duplications"] += 1

    return node


def grow_family(state, parent, species_root, family):
    cfg = state["config"]
    rng = state["rng"]
    duplication_rate = cfg["late_duplication_rate"]
    loss_rate = cfg["loss_rate"]
    event_rate = duplication_rate + loss_rate
    multipliers = cfg["branch_rate_multipliers"]
    family_rate = multipliers["family"].get(family, 1.0)

    # Each pending entry is a gene copy and the species branch it follows.
    pending = [(parent, species_root)]

    while pending:
        parent, species = pending.pop()
        species_name = species["name"]
        age = species["age"]

        # Without an intervening event, the copy reaches a split or a tip.
        event = "tip"
        if species["children"]:
            event = "speciation"

        # The ancestral branch leading into the species root has no copy events.
        branch_name = None
        if species is not species_root:
            branch_name = species_name
            if event_rate:
                wait = rng.expovariate(event_rate)
                event_age = parent["age"] - wait

                # A loss ends this copy. A duplication moves the next node to the event age.
                if event_age > age + 1e-12:
                    if rng.random() < loss_rate / event_rate:
                        state["losses"] += 1
                        continue

                    age = event_age
                    event = "late_duplication"

        species_rate = multipliers["species"].get(branch_name, 1.0)
        multiplier = family_rate * species_rate

        node = add_gene_node(state, age, event, parent, family, species_name, multiplier)
        if node is None:
            return False

        if event == "late_duplication":
            # Both copies still have to reach the same end of this branch.
            pending.append((node, species))
            pending.append((node, species))
        elif event == "speciation":
            # Push the second child first so the first child is processed next.
            children = species["children"]
            pending.append((node, children[1]))
            pending.append((node, children[0]))

    return True


def prune(node):
    if node["event"] == "tip":
        return node

    # Keep only children that still lead to a gene.
    children = []
    for child in node["children"]:
        survivor = prune(child)
        if survivor is not None:
            children.append(survivor)

    node["children"] = children
    if not children:
        return

    # Collapsing a node keeps the full distance along the surviving branch.
    if len(children) == 1:
        child = children[0]
        child["length"] += node["length"]
        return child

    return node


def build_gene_tree(state, species_tree, family_tree):
    # The stem starts before the first ancestral family split.
    age = family_tree["age"] + state["config"]["stem_time"]
    root = add_gene_node(state, age, "origin")
    if root is None:
        return

    pending = [(family_tree, root)]
    while pending:
        branch, parent = pending.pop()

        # Each leaf of the ancestral family tree starts one family.
        if not branch["children"]:
            if not grow_family(state, parent, species_tree, branch["name"]):
                return

            continue

        split = add_gene_node(state, branch["age"], "early_duplication", parent)
        if split is None:
            return

        children = branch["children"]
        pending.append((children[1], split))
        pending.append((children[0], split))

    result = prune(root)
    if result is not None:
        # The surviving root has no incoming edge.
        result["length"] = 0.0

    return result
