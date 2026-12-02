"""
Runtime experiment for Sankoff's algorithm.

Vary the number of leaves and the number of binary characters. Each timing
is repeated, and the median is reported. Random trees and characters come
from simulate.py with seed 466.
"""

import csv
import os
import time

from sankoff import leaves_of, preorder, sankoff, to_newick
from simulate import random_binary_tree, simulate_binary_characters

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


LEAF_COUNTS = [4, 8, 16, 32]
CHARACTER_COUNTS = [10, 50, 100]
REPEATS = 5
SEED = 466
FLIP_PROBABILITY = 0.2


def median(values):
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2 == 1:
        return ordered[middle]
    return (ordered[middle - 1] + ordered[middle]) / 2.0


def mean(values):
    return sum(values) / float(len(values))


def time_dataset(root, characters):
    """Time one full pass over every character. The timer excludes data generation."""
    start = time.perf_counter()
    scores = []
    for character in characters:
        result = sankoff(root, character["leaves"], (0, 1))
        scores.append(result["score"])
    elapsed = time.perf_counter() - start
    return elapsed, scores


def build_datasets(rng):
    datasets = []
    for num_leaves in LEAF_COUNTS:
        tree = random_binary_tree(num_leaves, rng)
        for num_characters in CHARACTER_COUNTS:
            characters = simulate_binary_characters(
                tree, num_characters, FLIP_PROBABILITY, rng
            )
            datasets.append({
                "leaves": num_leaves,
                "nodes": len(list_nodes(tree)),
                "characters": num_characters,
                "tree": tree,
                "data": characters,
            })
    return datasets


def list_nodes(root):
    return preorder(root)


def write_simulated_example(dataset):
    """Save the 10-character matrices so the simulated inputs are in the repository."""
    if dataset["characters"] != 10:
        return
    folder = "data/simulated"
    os.makedirs(folder, exist_ok=True)
    leaves = dataset["leaves"]
    tree_path = os.path.join(folder, "tree_" + str(leaves) + ".nwk")
    csv_path = os.path.join(folder, "characters_" + str(leaves) + ".csv")

    with open(tree_path, "w") as handle:
        handle.write(to_newick(dataset["tree"]) + ";\n")

    leaf_names = [leaf.name for leaf in leaves_of(dataset["tree"])]
    with open(csv_path, "w", newline="") as handle:
        writer = csv.writer(handle)
        header = ["taxon"]
        for index in range(dataset["characters"]):
            header.append("c" + str(index + 1))
        writer.writerow(header)
        for name in leaf_names:
            row = [name]
            for character in dataset["data"]:
                row.append(character["leaves"][name])
            writer.writerow(row)


def plot_runtime(rows, output_path):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for num_characters in CHARACTER_COUNTS:
        xs = []
        ys = []
        for row in rows:
            if row["characters"] == num_characters:
                xs.append(row["leaves"])
                ys.append(row["median_seconds"])
        ax.plot(xs, ys, marker="o", label=str(num_characters) + " characters")

    ax.set_xlabel("Number of leaves")
    ax.set_ylabel("Median runtime (seconds)")
    ax.set_title("Sankoff runtime on simulated binary characters")
    ax.set_xticks(LEAF_COUNTS)
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.5)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def main():
    import random
    rng = random.Random(SEED)
    datasets = build_datasets(rng)

    # One untimed call so the first measured run is not the first call.
    warmup = datasets[0]
    time_dataset(warmup["tree"], warmup["data"])

    rows = []
    for dataset in datasets:
        write_simulated_example(dataset)
        times = []
        scores = None
        for _ in range(REPEATS):
            elapsed, scores = time_dataset(dataset["tree"], dataset["data"])
            times.append(elapsed)

        true_changes = [character["true_changes"] for character in dataset["data"]]
        fewer = 0
        for score, truth in zip(scores, true_changes):
            if score > truth:
                raise RuntimeError("Parsimony score exceeded the simulated history")
            if score < truth:
                fewer += 1

        row = {
            "leaves": dataset["leaves"],
            "nodes": dataset["nodes"],
            "characters": dataset["characters"],
            "median_seconds": median(times),
            "min_seconds": min(times),
            "max_seconds": max(times),
            "mean_parsimony": mean(scores),
            "mean_true_changes": mean(true_changes),
            "characters_below_simulated": fewer,
        }
        rows.append(row)
        print(
            "leaves={leaves} characters={characters} median={median_seconds:.6f}s "
            "mean_score={mean_parsimony:.2f} mean_simulated_changes={mean_true_changes:.2f}".format(
                **row
            )
        )

    os.makedirs("results", exist_ok=True)
    csv_path = "results/runtime.csv"
    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in rows:
            stored = dict(row)
            for key in ("median_seconds", "min_seconds", "max_seconds"):
                stored[key] = "{:.6f}".format(row[key])
            stored["mean_parsimony"] = "{:.4f}".format(row["mean_parsimony"])
            stored["mean_true_changes"] = "{:.4f}".format(row["mean_true_changes"])
            writer.writerow(stored)

    plot_runtime(rows, "results/runtime.png")
    print("Wrote results/runtime.csv and results/runtime.png")

    # Also draw the small course example while we are producing figures.
    from visualize import main as draw_example
    print()
    draw_example()


if __name__ == "__main__":
    main()
