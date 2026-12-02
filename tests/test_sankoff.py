"""Tests for Sankoff's algorithm and the small-tree exhaustive check."""

import os
import random
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from sankoff import (
    exhaustive_min_score,
    labeling_cost,
    leaves_of,
    load_characters,
    parse_newick,
    parse_state,
    preorder,
    sankoff,
    sankoff_characters,
)
from simulate import random_binary_tree, simulate_binary_characters


EXAMPLE_TREE = "((A,B)X,(C,D)Y)Root;"


def solve(newick, states, alphabet=(0, 1)):
    root = parse_newick(newick)
    result = sankoff(root, states, alphabet)
    return root, result


class TestSankoff(unittest.TestCase):
    def test_all_leaves_zero(self):
        states = {"A": 0, "B": 0, "C": 0, "D": 0}
        root, result = solve(EXAMPLE_TREE, states)
        self.assertEqual(result["score"], 0)
        for node in ("Root", "X", "Y", "A", "B", "C", "D"):
            self.assertEqual(result["assignment"][node], 0)
        self.assertEqual(result["changes"], [])
        self.assertEqual(exhaustive_min_score(root, states)[0], 0)
        self.assertEqual(exhaustive_min_score(root, states)[1], 1)

    def test_all_leaves_one(self):
        # Tie-breaking prefers 0 only when the costs are equal.
        # Here state 1 is strictly better, so the assignment is all ones.
        states = {"A": 1, "B": 1, "C": 1, "D": 1}
        root, result = solve(EXAMPLE_TREE, states)
        self.assertEqual(result["score"], 0)
        for node in ("Root", "X", "Y", "A", "B", "C", "D"):
            self.assertEqual(result["assignment"][node], 1)
        self.assertEqual(result["changes"], [])
        self.assertEqual(exhaustive_min_score(root, states)[0], 0)

    def test_one_change_on_internal_edge(self):
        # Leaves 0, 0, 1, 1. One optimal labeling puts the single change on Root -> Y.
        states = {"A": 0, "B": 0, "C": 1, "D": 1}
        root, result = solve(EXAMPLE_TREE, states)
        self.assertEqual(result["score"], 1)
        self.assertEqual(result["assignment"]["Root"], 0)
        self.assertEqual(result["assignment"]["X"], 0)
        self.assertEqual(result["assignment"]["Y"], 1)
        self.assertEqual(result["changes"], [("Root", "Y", 0, 1)])
        self.assertEqual(labeling_cost(root, result["assignment"]), 1)

        best, count = exhaustive_min_score(root, states)
        self.assertEqual(best, 1)
        # Root = 1, X = 0, Y = 1 is a second optimal labeling.
        self.assertEqual(count, 2)

    def test_single_leaf_must_change(self):
        newick = "((A,B)X,(C,(D,E)Z)Y)Root;"
        states = {"A": 0, "B": 0, "C": 0, "D": 0, "E": 1}
        root, result = solve(newick, states)
        self.assertEqual(result["score"], 1)
        self.assertEqual(exhaustive_min_score(root, states)[0], 1)
        self.assertEqual(labeling_cost(root, result["assignment"]), 1)
        # The change has to reach E, and every other leaf is 0.
        self.assertEqual(result["assignment"]["E"], 1)
        self.assertEqual(result["assignment"]["A"], 0)

    def test_multiple_changes(self):
        states = {"A": 0, "B": 1, "C": 0, "D": 1}
        root, result = solve(EXAMPLE_TREE, states)
        self.assertEqual(result["score"], 2)
        self.assertEqual(result["assignment"]["Root"], 0)
        self.assertEqual(result["assignment"]["X"], 0)
        self.assertEqual(result["assignment"]["Y"], 0)
        self.assertEqual(result["changes"], [("X", "B", 0, 1), ("Y", "D", 0, 1)])
        best, count = exhaustive_min_score(root, states)
        self.assertEqual(best, 2)
        self.assertEqual(count, 2)

    def test_multiple_characters(self):
        root = parse_newick(EXAMPLE_TREE)
        taxa = {
            "A": [0, 1, 0],
            "B": [0, 1, 1],
            "C": [1, 0, 0],
            "D": [1, 0, 1],
        }
        results, total = sankoff_characters(root, taxa, (0, 1))
        self.assertEqual([item["score"] for item in results], [1, 1, 2])
        self.assertEqual(total, 4)
        # Second character: the change is between Root and X under the tie-break.
        self.assertEqual(results[1]["assignment"]["Root"], 0)
        self.assertEqual(results[1]["assignment"]["X"], 1)
        self.assertEqual(results[1]["assignment"]["Y"], 0)
        self.assertEqual(results[1]["changes"], [("Root", "X", 0, 1)])

    def test_example_files(self):
        tree_path = os.path.join(ROOT, "data", "example_tree.nwk")
        csv_path = os.path.join(ROOT, "data", "example_characters.csv")
        with open(tree_path) as handle:
            root = parse_newick(handle.read())
        names, taxa = load_characters(csv_path, (0, 1))
        self.assertEqual(names, ["mut1", "mut2", "mut3"])
        results, total = sankoff_characters(root, taxa, (0, 1))
        self.assertEqual(total, 4)
        self.assertEqual(results[0]["changes"], [("Root", "Y", 0, 1)])

    def test_traceback_matches_leaf_observations(self):
        states = {"A": 0, "B": 1, "C": 1, "D": 0}
        root, result = solve(EXAMPLE_TREE, states)
        for name, state in states.items():
            self.assertEqual(result["assignment"][name], state)
        self.assertEqual(labeling_cost(root, result["assignment"]), result["score"])

    def test_dna_alphabet(self):
        states = {"A": "A", "B": "A", "C": "G", "D": "G"}
        root, result = solve(EXAMPLE_TREE, states, ("A", "C", "G", "T"))
        self.assertEqual(result["score"], 1)
        self.assertEqual(result["assignment"]["Root"], "A")
        self.assertEqual(result["assignment"]["X"], "A")
        self.assertEqual(result["assignment"]["Y"], "G")
        self.assertEqual(result["changes"], [("Root", "Y", "A", "G")])
        best, count = exhaustive_min_score(root, states, ("A", "C", "G", "T"))
        self.assertEqual(best, 1)
        self.assertGreaterEqual(count, 2)

    def test_random_trees_match_exhaustive_search(self):
        rng = random.Random(466)
        for num_leaves in (4, 5, 6):
            for _ in range(4):
                tree = random_binary_tree(num_leaves, rng)
                characters = simulate_binary_characters(tree, 3, 0.3, rng)
                for character in characters:
                    result = sankoff(tree, character["leaves"], (0, 1))
                    best, count = exhaustive_min_score(tree, character["leaves"], (0, 1))
                    self.assertEqual(result["score"], best)
                    self.assertGreaterEqual(count, 1)
                    self.assertEqual(
                        labeling_cost(tree, result["assignment"]),
                        result["score"],
                    )
                    self.assertLessEqual(result["score"], character["true_changes"])


class TestBiological(unittest.TestCase):
    def test_cox2_columns_match_exhaustive_search(self):
        tree_path = os.path.join(ROOT, "data", "biological", "tree.nwk")
        csv_path = os.path.join(ROOT, "data", "biological", "variable_sites.csv")
        alphabet = ("A", "C", "G", "T")
        with open(tree_path) as handle:
            root = parse_newick(handle.read())
        names, taxa = load_characters(csv_path, alphabet)
        results, total = sankoff_characters(root, taxa, alphabet)
        self.assertEqual(len(names), 152)
        self.assertEqual(total, 172)

        leaf_names = [leaf.name for leaf in leaves_of(root)]
        for index, result in enumerate(results):
            column = {name: taxa[name][index] for name in leaf_names}
            best, count = exhaustive_min_score(root, column, alphabet)
            self.assertEqual(result["score"], best)
            self.assertGreaterEqual(count, 1)
            self.assertEqual(labeling_cost(root, result["assignment"]), result["score"])

        site = names.index("site_42")
        self.assertEqual(results[site]["assignment"]["Human"], "C")
        self.assertEqual(results[site]["assignment"]["Chimpanzee"], "C")
        self.assertEqual(results[site]["assignment"]["Gorilla"], "T")
        self.assertEqual(results[site]["assignment"]["Orangutan"], "T")
        self.assertEqual(results[site]["changes"], [("HCG", "HC", "T", "C")])


class TestInput(unittest.TestCase):
    def test_unlabeled_internal_nodes_and_branch_lengths(self):
        root = parse_newick("((A:0.1,B:0.2):0.3,(C:0.4,D:0.4):0.5);")
        self.assertEqual([leaf.name for leaf in leaves_of(root)], ["A", "B", "C", "D"])
        self.assertEqual(len([node for node in preorder(root) if node.children]), 3)

    def test_reject_non_binary(self):
        with self.assertRaises(ValueError):
            parse_newick("(A,B,C);")

    def test_reject_duplicate_name(self):
        with self.assertRaises(ValueError):
            parse_newick("((A,B)A,(C,D)Y)Root;")

    def test_reject_mismatched_taxa(self):
        root = parse_newick(EXAMPLE_TREE)
        taxa = {"A": [0], "B": [0], "C": [1], "Z": [1]}
        with self.assertRaises(ValueError):
            sankoff_characters(root, taxa, (0, 1))

    def test_reject_non_binary_state(self):
        with self.assertRaises(ValueError):
            parse_state("2", (0, 1))


if __name__ == "__main__":
    unittest.main()
