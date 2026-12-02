"""
Small simulated datasets for Sankoff's algorithm.

Trees are random rooted binary trees. Binary characters are made by starting
at state 0 at the root and flipping the state on each edge with a fixed
probability. This is only a way to obtain leaf observations. It is not a
model of tumor evolution.
"""

from sankoff import TreeNode, leaves_of


def random_binary_tree(num_leaves, rng):
    """
    Build a rooted binary tree by repeatedly joining two random subtrees
    until one tree remains.
    """
    if num_leaves < 2:
        raise ValueError("Need at least two leaves")

    pool = []
    for i in range(num_leaves):
        pool.append(TreeNode("L" + str(i + 1)))

    next_id = 1
    while len(pool) > 1:
        left = pool.pop(rng.randrange(len(pool)))
        right = pool.pop(rng.randrange(len(pool)))
        parent = TreeNode("N" + str(next_id), [left, right])
        next_id += 1
        pool.append(parent)
    return pool[0]


def simulate_binary_characters(root, num_characters, flip_probability, rng):
    """
    For each character, start at 0 at the root. On an edge, replace the
    state by 1 - state with probability flip_probability.

    true_changes is the number of flips in that simulated history. An
    optimal parsimony score is at most true_changes, because the simulated
    labeling is one feasible solution when the root is fixed at 0, and
    Sankoff may choose a different labeling with fewer changes.
    """
    if not 0 <= flip_probability <= 1:
        raise ValueError("flip_probability must be between 0 and 1")

    characters = []
    for _ in range(num_characters):
        true_assignment = {}
        true_changes = 0

        def walk(node, state):
            nonlocal true_changes
            true_assignment[node.name] = state
            for child in node.children:
                child_state = state
                if rng.random() < flip_probability:
                    child_state = 1 - state
                    true_changes += 1
                walk(child, child_state)

        walk(root, 0)

        observed = {}
        for leaf in leaves_of(root):
            observed[leaf.name] = true_assignment[leaf.name]
        characters.append({
            "leaves": observed,
            "true_changes": true_changes,
        })
    return characters
