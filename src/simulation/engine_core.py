"""Shared gene-lineage simulation and JC69 sequence evolution.

Pseudocode
    Follow each gene lineage along the species branches
    Draw duplication and loss events and record the gene tree
    Remove branches without surviving genes and label the leaves
    Evolve bases along each branch using its length
"""

import math
from collections import Counter


class Species:
    def __init__(self, name, incoming_time=0.0, children=None, age=0.0):
        self.name = name
        self.incoming_time = incoming_time
        if children is None:
            children = []
        self.children = children
        self.age = age


class Gene:
    def __init__(self, node_id, age, event, family=None, species=None,
                 length=0.0, children=None, label=None):
        self.node_id = node_id
        self.age = age
        self.event = event
        self.family = family
        self.species = species
        self.length = length  # incoming edge, substitutions/site
        if children is None:
            children = []
        self.children = children
        self.label = label


class AttemptOverflow(Exception):
    """A high birth rate generated too many event nodes in one attempt."""


class Simulator:
    def __init__(self, config, species, rng):
        self.cfg = config
        self.species = species
        self.rng = rng
        self.next_id = 0
        self.events = []
        self.max_events = config.get("max_events_per_attempt", 100000)

    def node(self, age, event, parent, family=None, species=None, multiplier=1.0):
        self.next_id += 1
        if self.next_id > self.max_events:
            raise AttemptOverflow("Event count exceeded max_events_per_attempt")
        duration = 0.0
        if parent is not None:
            duration = parent.age - age
        if duration < -1e-9:
            raise RuntimeError("Event times are in the wrong order.")
        length = max(0.0, duration) * self.cfg["substitution_rate"] * multiplier
        item = Gene(self.next_id, age, event, family, species, length)
        if parent is not None:
            parent.children.append(item)
        if event in ("early_duplication", "late_duplication", "speciation"):
            self.events.append({"event": event, "node_id": item.node_id,
                                "age": age, "family": family, "species_branch": species})
        return item

    def factor(self, family, species_branch=None):
        settings = self.cfg["branch_rate_multipliers"]
        family_factor = settings.get("family", {}).get(family, 1.0)
        species_factor = settings.get("species", {}).get(species_branch, 1.0)
        return family_factor * species_factor

    def family_at_species_root(self, parent, family):
        self.evolve_species(parent, self.species, family, None)

    def evolve_species(self, parent, species_node, family, branch_name):
        """One lineage from parent.age down an incoming species branch."""
        birth = 0.0
        death = 0.0
        if branch_name is not None:
            birth = self.cfg["late_duplication_rate"]
            death = self.cfg["loss_rate"]
        rate = birth + death
        if rate:
            wait = self.rng.expovariate(rate)
            event_age = parent.age - wait
            if event_age > species_node.age + 1e-12:
                if self.rng.random() < death / rate:
                    self.events.append({"event": "loss", "age": event_age,
                                        "family": family, "species_branch": branch_name,
                                        "parent_node_id": parent.node_id})
                    return
                duplicate = self.node(event_age, "late_duplication", parent,
                                      family, branch_name, self.factor(family, branch_name))
                self.evolve_species(duplicate, species_node, family, branch_name)
                self.evolve_species(duplicate, species_node, family, branch_name)
                return
        if not species_node.children:
            self.node(species_node.age, "tip", parent, family, species_node.name,
                      self.factor(family, branch_name))
            return
        split = self.node(species_node.age, "speciation", parent, family,
                          species_node.name, self.factor(family, branch_name))
        for child in species_node.children:
            self.evolve_species(split, child, family, child.name)


def prune(node):
    if node.event == "tip":
        return node
    surviving_children = []
    for child in node.children:
        survivor = prune(child)
        if survivor is not None:
            surviving_children.append(survivor)
    node.children = surviving_children
    if not surviving_children:
        return None
    if len(surviving_children) == 1:
        # Carry the removed edge length forward to the remaining child.
        child = surviving_children[0]
        child.length += node.length
        return child
    return node


def tips(root):
    if not root.children:
        return [root]
    leaves = []
    for child in root.children:
        leaves.extend(tips(child))
    return leaves


def label_tips(root):
    leaves = tips(root)
    counts = Counter()
    for leaf in leaves:
        assert leaf.family is not None and leaf.species is not None
        key = leaf.family, leaf.species
        counts[key] += 1
        leaf.label = f"{leaf.family}__{leaf.species}__copy{counts[key]}"
    return leaves


def newick(root):
    def render(node, is_root):
        if node.children:
            branches = []
            for child in node.children:
                branches.append(render(child, False))
            label = "(" + ",".join(branches) + ")"
        else:
            assert node.label is not None
            label = node.label
        if is_root:
            return label
        return f"{label}:{node.length:.12g}"
    return render(root, True) + ";\n"


def evolve_sequence(seq, length, rng):
    probability_change = -0.75 * math.expm1(-4.0 * length / 3.0)
    alphabet = "ACGT"
    result = []
    for base in seq:
        if rng.random() < probability_change:
            new_index = (alphabet.index(base) + rng.randrange(1, 4)) % 4
            result.append(alphabet[new_index])
        else:
            result.append(base)
    return "".join(result)
