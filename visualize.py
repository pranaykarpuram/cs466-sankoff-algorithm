"""Draw a rooted tree with one ancestral-state assignment."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sankoff import leaves_of, preorder, run


def node_positions(root):
    """Leaves are spaced evenly. Each internal node sits at the mean height of its children."""
    positions = {}
    next_leaf = [0]

    def place(node, depth):
        if not node.children:
            y = next_leaf[0]
            next_leaf[0] += 1
            positions[node.name] = (depth, y)
            return y

        child_heights = []
        for child in node.children:
            child_heights.append(place(child, depth + 1))
        y = sum(child_heights) / float(len(child_heights))
        positions[node.name] = (depth, y)
        return y

    place(root, 0)
    return positions


def draw_tree(root, assignment, score, character_name, output_path):
    positions = node_positions(root)
    max_depth = max(x for x, y in positions.values())

    fig, ax = plt.subplots(figsize=(8, 5))
    for node in preorder(root):
        x, y = positions[node.name]
        for child in node.children:
            cx, cy = positions[child.name]
            changed = assignment[node.name] != assignment[child.name]
            if changed:
                color = "#b03a2e"
                width = 2.4
            else:
                color = "#34495e"
                width = 1.4
            ax.plot([x, cx], [y, cy], color=color, linewidth=width, zorder=1)

        ax.scatter(
            [x], [y], s=220, color="white", edgecolors="#1f2a36",
            linewidths=1.2, zorder=2,
        )
        label = node.name + ": " + str(assignment[node.name])
        if node.children:
            ax.text(x, y + 0.22, label, ha="center", va="bottom", fontsize=10)
        else:
            ax.text(x + 0.12, y, label, ha="left", va="center", fontsize=10)

    ax.set_xlim(-0.45, max_depth + 1.15)
    leaf_count = len(leaves_of(root))
    ax.set_ylim(-0.6, max(leaf_count - 0.4, 1))
    ax.set_axis_off()
    ax.set_title(
        "Character " + str(character_name) + "    parsimony score " + str(score),
        fontsize=13,
    )

    # Short legend: red edges are the changes counted by the parsimony score.
    ax.plot([], [], color="#34495e", linewidth=1.4, label="no change")
    ax.plot([], [], color="#b03a2e", linewidth=2.4, label="state change")
    ax.legend(frameon=False, loc="lower left")

    fig.tight_layout()
    folder = os.path.dirname(output_path)
    if folder:
        os.makedirs(folder, exist_ok=True)
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def main():
    root, names, results, total, text = run(
        "data/example_tree.nwk",
        "data/example_characters.csv",
        (0, 1),
    )
    # The figure shows the first character, the four-leaf example from the proposal.
    draw_tree(
        root,
        results[0]["assignment"],
        results[0]["score"],
        names[0],
        "results/example_tree.png",
    )
    print(text)
    print()
    print("Wrote results/example_tree.png")


if __name__ == "__main__":
    main()
