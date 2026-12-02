"""
Sankoff's algorithm for the Small Maximum Parsimony Problem.

CS 466, University of Illinois Urbana-Champaign
Lecture 14 (Mohammed El-Kebir): Character-Based Phylogeny

The phylogenetic tree is given. This program assigns states to internal
nodes; it does not search for a tree topology.
"""

import argparse
import csv
import math


class TreeNode:
    def __init__(self, name, children=None):
        self.name = name
        self.children = [] if children is None else children


def change_cost(state_a, state_b):
    """c(s, t) from Lecture 14. Equal states cost 0, otherwise the cost is 1."""
    if state_a == state_b:
        return 0
    return 1


def leaves_of(node):
    if not node.children:
        return [node]
    leaves = []
    for child in node.children:
        leaves.extend(leaves_of(child))
    return leaves


def preorder(node):
    nodes = [node]
    for child in node.children:
        nodes.extend(preorder(child))
    return nodes


def parse_newick(newick):
    """
    Read a rooted binary tree in Newick format.
    Internal nodes without names are labeled N1, N2, ... in the order visited.
    Branch lengths, if present, are ignored.
    """
    text = "".join(newick.split())
    if text.endswith(";"):
        text = text[:-1]
    if text == "":
        raise ValueError("Newick string is empty")

    pos = 0
    unnamed = 0

    def read_label():
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in "(),;:":
            pos += 1
        label = text[start:pos]
        if pos < len(text) and text[pos] == ":":
            pos += 1
            while pos < len(text) and text[pos] not in "(),;":
                pos += 1
        return label

    def parse_subtree():
        nonlocal pos, unnamed
        if pos >= len(text):
            raise ValueError("Newick string ended unexpectedly")

        if text[pos] == "(":
            pos += 1
            children = []
            while True:
                children.append(parse_subtree())
                if pos >= len(text):
                    raise ValueError("Unbalanced parentheses in Newick string")
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                    break
                raise ValueError("Expected ',' or ')' in Newick string")

            label = read_label()
            if label == "":
                unnamed += 1
                label = "N" + str(unnamed)
            if len(children) != 2:
                raise ValueError(
                    "Node " + label + " has " + str(len(children))
                    + " children; expected a binary tree"
                )
            return TreeNode(label, children)

        label = read_label()
        if label == "":
            raise ValueError("A leaf is missing its name")
        return TreeNode(label)

    root = parse_subtree()
    if pos != len(text):
        raise ValueError("Extra characters at the end of the Newick string")

    seen = set()
    for node in preorder(root):
        if node.name in seen:
            raise ValueError("Duplicate node name: " + node.name)
        seen.add(node.name)

    if len(leaves_of(root)) < 2:
        raise ValueError("Expected a rooted tree with at least two leaves")
    return root


def to_newick(node):
    if not node.children:
        return node.name
    parts = [to_newick(child) for child in node.children]
    return "(" + ",".join(parts) + ")" + node.name


def load_characters(path, alphabet):
    """
    Read a character matrix.
    The first column is named taxon. Each remaining column is one character.
    """
    alphabet = tuple(alphabet)
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or "taxon" not in reader.fieldnames:
            raise ValueError("Character file must have a taxon column")

        character_names = []
        for name in reader.fieldnames:
            if name is None or name.strip() == "":
                raise ValueError("Character file has a blank column name")
            if name != "taxon":
                character_names.append(name)
        if not character_names:
            raise ValueError("Character file has no character columns")

        taxa = {}
        for row in reader:
            taxon = (row.get("taxon") or "").strip()
            if taxon == "":
                raise ValueError("A row is missing its taxon name")
            if taxon in taxa:
                raise ValueError("Duplicate taxon: " + taxon)

            states = []
            for name in character_names:
                raw = row.get(name)
                if raw is None or raw.strip() == "":
                    raise ValueError(
                        "Missing state for taxon " + taxon + ", character " + name
                    )
                states.append(parse_state(raw.strip(), alphabet))
            taxa[taxon] = states

    if not taxa:
        raise ValueError("Character file has no data rows")
    return character_names, taxa


def parse_state(raw, alphabet):
    if set(alphabet) == {0, 1}:
        if raw not in ("0", "1"):
            raise ValueError("Expected state 0 or 1, found '" + raw + "'")
        return int(raw)

    state = raw.upper()
    if state not in alphabet:
        allowed = ", ".join(str(item) for item in alphabet)
        raise ValueError(
            "State '" + raw + "' is not in the alphabet {" + allowed + "}"
        )
    return state


def check_taxa(root, taxa):
    leaf_names = [leaf.name for leaf in leaves_of(root)]
    missing = [name for name in leaf_names if name not in taxa]
    extra = [name for name in taxa if name not in leaf_names]
    if missing or extra:
        message = "Leaf names in the tree and character matrix do not match."
        if missing:
            message += " Missing from the matrix: " + ", ".join(missing) + "."
        if extra:
            message += " Not in the tree: " + ", ".join(extra) + "."
        raise ValueError(message)


def sankoff(root, leaf_states, alphabet=(0, 1)):
    """
    One character. Returns the minimum parsimony score, one optimal
    assignment, and the edges where the assigned states differ.

    mu[node][state] is mu(v, s) from Lecture 14: the minimum number of
    changes in the subtree of v when v is given state s.
    """
    alphabet = tuple(alphabet)
    for leaf in leaves_of(root):
        if leaf.name not in leaf_states:
            raise ValueError("No observed state for leaf " + leaf.name)
        if leaf_states[leaf.name] not in alphabet:
            raise ValueError(
                "Observed state of leaf " + leaf.name + " is not in the alphabet"
            )

    # Filled in postorder, so children are finished before their parent.
    mu = {}

    def compute(node):
        for child in node.children:
            compute(child)

        mu[node.name] = {}

        # Leaf base case. The observed state costs 0. Any other state is
        # impossible, which the lecture writes as infinity.
        if not node.children:
            observed = leaf_states[node.name]
            for state in alphabet:
                if state == observed:
                    mu[node.name][state] = 0
                else:
                    mu[node.name][state] = math.inf
            return

        # Internal node:
        # mu(v, s) = sum over children w in delta(v) of
        #            min over t in Sigma of [c(s, t) + mu(w, t)]
        for state in alphabet:
            total = 0
            for child in node.children:
                best_for_child = math.inf
                for child_state in alphabet:
                    candidate = change_cost(state, child_state) + mu[child.name][child_state]
                    if candidate < best_for_child:
                        best_for_child = candidate
                total += best_for_child
            mu[node.name][state] = total

    compute(root)

    # Traceback starts at the root and walks toward the leaves.
    # If several states share the same cost, the earlier one in alphabet wins.
    # For binary characters that means state 0 is preferred over state 1.
    assignment = {}
    changes = []

    def choose(node, parent_state):
        best_state = None
        best_cost = math.inf
        for state in alphabet:
            if parent_state is None:
                cost = mu[node.name][state]
            else:
                cost = change_cost(parent_state, state) + mu[node.name][state]
            if cost < best_cost:
                best_cost = cost
                best_state = state

        assignment[node.name] = best_state
        for child in node.children:
            choose(child, best_state)
            child_state = assignment[child.name]
            # A change is an edge whose two endpoints received different states.
            if child_state != best_state:
                changes.append((node.name, child.name, best_state, child_state))

    choose(root, None)
    score = mu[root.name][assignment[root.name]]
    if score == math.inf:
        raise ValueError("No finite ancestral assignment exists for this character")

    return {
        "score": score,
        "assignment": assignment,
        "changes": changes,
        "mu": mu,
    }


def sankoff_characters(root, taxa, alphabet=(0, 1)):
    """Solve every character separately and add the scores. Characters do not interact."""
    check_taxa(root, taxa)
    leaf_names = [leaf.name for leaf in leaves_of(root)]
    num_characters = len(taxa[leaf_names[0]])
    for name in leaf_names:
        if len(taxa[name]) != num_characters:
            raise ValueError("Taxon " + name + " does not have an entry for every character")

    results = []
    total = 0
    for index in range(num_characters):
        column = {}
        for name in leaf_names:
            column[name] = taxa[name][index]
        result = sankoff(root, column, alphabet)
        results.append(result)
        total += result["score"]
    return results, total


def labeling_cost(root, assignment):
    """Parsimony score of one complete labeling: 1 for each edge whose states differ."""
    total = 0

    def walk(node):
        nonlocal total
        for child in node.children:
            total += change_cost(assignment[node.name], assignment[child.name])
            walk(child)

    walk(root)
    return total


def exhaustive_min_score(root, leaf_states, alphabet=(0, 1)):
    """
    Brute-force check for small trees. Try every labeling of the internal
    nodes, score it, and return the minimum score and how many labelings
    achieve it. This is only a validation tool.
    """
    alphabet = tuple(alphabet)
    internal = [node for node in preorder(root) if node.children]
    total = 1
    for _ in internal:
        total *= len(alphabet)
    if total > 20000:
        raise ValueError(
            "Exhaustive search is limited to small trees "
            "(at most 20000 internal labelings)"
        )

    best = math.inf
    count = 0
    index = [0] * len(internal)

    for _ in range(total):
        assignment = dict(leaf_states)
        for i, node in enumerate(internal):
            assignment[node.name] = alphabet[index[i]]
        cost = labeling_cost(root, assignment)
        if cost < best:
            best = cost
            count = 1
        elif cost == best:
            count += 1

        for i in range(len(internal)):
            index[i] += 1
            if index[i] < len(alphabet):
                break
            index[i] = 0

    return best, count


def format_result(character_name, result, root):
    lines = [
        "Character: " + character_name,
        "Parsimony score: " + str(result["score"]),
        "One optimal assignment:",
    ]
    for node in preorder(root):
        lines.append("  " + node.name + ": " + str(result["assignment"][node.name]))
    if result["changes"]:
        lines.append("State changes:")
        for parent, child, before, after in result["changes"]:
            lines.append(
                "  " + parent + " -> " + child
                + " (" + str(before) + " -> " + str(after) + ")"
            )
    else:
        lines.append("State changes: none")
    return "\n".join(lines)


def format_dp(result, alphabet):
    lines = ["DP table mu(v, s):"]
    for name in result["mu"]:
        parts = []
        for state in alphabet:
            cost = result["mu"][name][state]
            if cost == math.inf:
                shown = "inf"
            else:
                shown = str(cost)
            parts.append(str(state) + ":" + shown)
        lines.append("  " + name + "  " + "  ".join(parts))
    return "\n".join(lines)


def run(tree_path, character_path, alphabet, show_dp=False):
    with open(tree_path) as handle:
        root = parse_newick(handle.read())
    character_names, taxa = load_characters(character_path, alphabet)
    results, total = sankoff_characters(root, taxa, alphabet)

    blocks = []
    for name, result in zip(character_names, results):
        blocks.append(format_result(name, result, root))
        if show_dp:
            blocks.append(format_dp(result, alphabet))
    blocks.append("Total parsimony score: " + str(total))
    text = "\n\n".join(blocks)
    return root, character_names, results, total, text


def main():
    parser = argparse.ArgumentParser(
        description="Sankoff's algorithm for the small parsimony problem"
    )
    parser.add_argument("--tree", required=True, help="Rooted binary tree in Newick format")
    parser.add_argument("--characters", required=True, help="CSV character matrix")
    parser.add_argument(
        "--alphabet",
        choices=["binary", "dna"],
        default="binary",
        help="binary uses states 0 and 1; dna uses A, C, G, and T",
    )
    parser.add_argument(
        "--show-dp",
        action="store_true",
        help="Print the DP table mu(v, s) for each character",
    )
    args = parser.parse_args()

    if args.alphabet == "binary":
        alphabet = (0, 1)
    else:
        alphabet = ("A", "C", "G", "T")

    try:
        _, _, _, _, text = run(args.tree, args.characters, alphabet, args.show_dp)
    except ValueError as error:
        raise SystemExit("Error: " + str(error))
    print(text)


if __name__ == "__main__":
    main()
