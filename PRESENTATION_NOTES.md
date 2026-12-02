# Presentation notes

CS 466 project presentation, about 8–9 slides. These notes use the numbers produced by the code in this repository. Suggested timing is about one minute per slide.

## Slide 1. Title

**Implementing Sankoff's Algorithm for Ancestral State Reconstruction**

Pranay Karpuram and Rohit Datta  
CS 466, Introduction to Bioinformatics  
Professor Mohammed El-Kebir  
University of Illinois Urbana-Champaign

Speaker notes: This is a Type 1 project. We implemented the small parsimony algorithm from Lecture 14 and checked it against exhaustive search. We did not infer trees.

## Slide 2. Motivation and the small problem

Characters are discrete observations at the leaves: a mutation can be absent or present, or a site can be A, C, G, or T. Parsimony asks for a history with as few changes as possible.

Lecture 14 defines two problems. The large problem searches for the tree and the ancestral states. The small problem receives the rooted tree and only fills in the internal states. We solve the small problem. The tree topology is fixed because that is the problem statement, not because we claim the given tree is correct.

A most parsimonious labeling minimizes our cost. It is not guaranteed to be the true evolutionary history.

Speaker notes: Use the cancer motivation from lecture as the reason the small problem matters: given a cell tree, label ancestral nodes. Then say clearly that our program does not build that tree. If asked why dynamic programming is appropriate, go to slide 5: the state at a node separates that subtree from the rest of the tree.

## Slide 3. Example input

Tree:

```text
        Root
       /    \
      X      Y
     / \    / \
    A   B  C   D
```

Character `mut1`: A = 0, B = 0, C = 1, D = 1.

One optimal labeling is Root = 0, X = 0, Y = 1. The only change is the edge Root to Y. The parsimony score is 1.

Show `results/example_tree.png`. The red edge is that change.

Speaker notes: There is a second optimal labeling, Root = 1, X = 0, Y = 1, with the change on Root to X instead. Both have score 1. Exhaustive enumeration finds exactly these two. Our traceback keeps state 0 when the costs are equal, so it reports the first labeling. Say this out loud so it is clear we do not claim the labeling is unique.

## Slide 4. The recurrence

From Lecture 14. \(c(s, t) = 0\) if \(s = t\), and \(1\) otherwise. \(\delta(v)\) is the set of children of \(v\).

\(\mu(v, s)\) is the minimum number of changes in the subtree of \(v\) if \(v\) is given state \(s\).

- Leaf, wrong state: \(\infty\)
- Leaf, observed state: \(0\)
- Internal node: sum over children \(w\) of \(\min_t \bigl(c(s, t) + \mu(w, t)\bigr)\)

The score of the character is the minimum of \(\mu(\mathrm{root}, s)\) over states \(s\).

Each column of the matrix is its own small problem. The total score is the sum of the column scores.

Speaker notes: \(\mu(v, s)\) is not the whole tree. It is only the subtree below \(v\), and only for one chosen state at \(v\). The edge cost \(c(s, t)\) is charged when the parent has state \(s\) and the child is given state \(t\). Because the children do not share any edges, the sum over children is correct.

## Slide 5. Bottom-up DP and traceback on `mut1`

Computed DP table:

| Node | \(\mu(v, 0)\) | \(\mu(v, 1)\) |
| --- | ---: | ---: |
| A | 0 | \(\infty\) |
| B | 0 | \(\infty\) |
| X | 0 | 2 |
| C | \(\infty\) | 0 |
| D | \(\infty\) | 0 |
| Y | 2 | 0 |
| Root | 1 | 1 |

The score is \(\min(1, 1) = 1\).

Traceback, preferring 0 on a tie:

- Root chooses 0.
- For X, state 0 costs \(c(0, 0) + 0 = 0\). State 1 costs \(c(0, 1) + 2 = 3\). Choose 0.
- For Y, state 0 costs \(c(0, 0) + 2 = 2\). State 1 costs \(c(0, 1) + 0 = 1\). Choose 1.
- The leaves are forced by the finite table entries.
- The only changed edge is Root (0) to Y (1).

Why this is optimal: any full labeling has a state at the root and a state at every other node. If the root state is fixed, the cheapest way to label each child subtree can be chosen separately. That cheapest continuation is exactly \(\min_t (c(s, t) + \mu(w, t))\). Doing this at every node, from the leaves upward, considers the best continuation of every partial choice. The root minimum is therefore the minimum over all labelings.

Trying every internal labeling instead would take \(2^{I}\) trials for \(I\) internal nodes. The recurrence does \(O(k)\) work per node per state, because the child tables are already known.

Speaker notes: Walk through X's row. Both children are 0, so assigning 0 to X costs nothing, and assigning 1 costs one change on each of the two edges. Y is the mirror image. At the root the two choices both total 1, for different reasons. This is the slide to linger on if the audience wants the algorithm rather than the biology.

## Slide 6. Implementation and complexity

`sankoff.py` follows the recurrence directly.

- Leaves write 0 for the observed state and infinity otherwise.
- Each internal node, for each candidate state, adds the best child-state choice.
- Traceback starts at the root and walks down.
- A change is an edge whose assigned states differ.
- Columns are solved separately and the scores are added.

For \(n\) nodes, \(m\) characters, and \(k\) states, the time is \(O(nmk^2)\). A rooted binary tree with \(\ell\) leaves has \(n = 2\ell - 1\) nodes. Our binary runs use \(k = 2\).

The same function accepts the nucleotide alphabet. The cost is still \(c(s, t)\). We did not add a general scoring matrix.

Speaker notes: Be ready to point at the two nested loops: one over the state of the parent, one over the state of the child. That inner pair of loops is the \(k^2\). The tree is fixed, so there is no search over topologies inside this bound.

## Slide 7. Validation against exhaustive search

For a small tree we list every assignment of states to internal nodes, score it by counting edges whose endpoints differ, and keep the minimum. Sankoff's score matches that minimum on:

- the all-zero and all-one trees (score 0; only one optimal labeling)
- `mut1` (score 1; two optimal labelings)
- the character with leaves 0, 1, 0, 1 (score 2; two optimal labelings)
- random trees with 4, 5, and 6 leaves, several characters each, seed 466
- all 152 variable COX2 columns (alphabet size 4; three internal nodes)

The traceback labeling has the same cost as the DP score, and it reproduces the observed leaf states. On simulated characters, the Sankoff score was always at most the number of flips used to generate the leaves.

Speaker notes: Exhaustive search is the correctness check, not the method we would run on a large tree. For 32 leaves there are 31 internal nodes, and \(2^{31}\) binary labelings is not a reasonable check. Agreement on the small cases is what supports the recurrence.

## Slide 8. Simulation, runtime, and the figure

Simulation, seed 466: grow a random rooted binary tree by joining random subtrees, then start each character at 0 at the root and flip the state on an edge with probability 0.2.

Median wall-clock time over 5 repeats, in seconds:

| Leaves | 10 characters | 50 characters | 100 characters |
| ---: | ---: | ---: | ---: |
| 4 | 0.000056 | 0.000321 | 0.000596 |
| 8 | 0.000116 | 0.000626 | 0.001196 |
| 16 | 0.000250 | 0.001246 | 0.002512 |
| 32 | 0.000555 | 0.002605 | 0.005146 |

Show `results/runtime.png` and `results/example_tree.png`.

For 100 characters, each doubling of the number of leaves about doubles the median time. At 32 leaves, 100 characters take about 9.3 times as long as 10 characters. That matches a linear dependence on nodes and on characters when \(k\) is fixed. The times are a few milliseconds, and the five repeats are not identical. At 4 leaves and 100 characters they ranged from 0.000512 to 0.001203 seconds. We should not describe the plot as perfect linear scaling.

On the 32-leaf, 100-character set, the mean parsimony score was 7.96 and the mean number of simulated flips was 12.24. For 96 of the 100 characters the parsimony score was strictly smaller than the number of flips. The simulated history is feasible, but it is often not the most parsimonious history.

Speaker notes: This is the slide that separates "optimal under the cost" from "what the simulation actually did." A reversal along a path can be explained by fewer changes than the process used.

## Slide 9. COX2 demonstration, limits, and conclusion

We took COX2 from four RefSeq mitochondrial genomes. The sequences were downloaded from NCBI and checked against the annotated coordinates.

- Human, NC_012920.1, *Homo sapiens*, COX2 at 7586..8269, YP_003024029.1
- Chimpanzee, NC_001643.1, *Pan troglodytes*, 7003..7686, NP_008189.1
- Gorilla, NC_011120.1, *Gorilla gorilla gorilla*, 7009..7692, YP_002120662.1
- Orangutan, NC_002083.1, *Pongo abelii*, 7023..7706, NP_007838.1

Each CDS is 684 bp. Human–chimpanzee identity is 619/684. We did not use COX1, because its annotated lengths on these records are 1542, 1542, 1537, and 1551.

The species tree is an input:

```text
(((Human,Chimpanzee)HC,Gorilla)HCG,Orangutan)Root;
```

There are 152 variable columns. Their total score is 172. Position 42 is C in human and chimpanzee and T in gorilla and orangutan. The score is 1, exhaustive search agrees, and the only change is HCG (T) to HC (C). Show `results/biological_tree.png`.

Limits to state explicitly:

- We reconstruct states on a given rooted binary tree. We do not infer the topology.
- The cost is one unit per change. Ties are broken deterministically, and only one optimal labeling is returned.
- Parsimony is not a likelihood and not a claim about cancer progression.
- The biological example is one mitochondrial gene and four species, using equal-length coding sequences rather than a gapped alignment.

Conclusion: Sankoff's recurrence computes the small-parsimony score in \(O(nmk^2)\) time, traceback returns one optimal ancestral labeling, and exhaustive search agrees on the small instances we tested.

Speaker notes: End on the fixed-tree point and the parsimony assumption. If there is a question about Fitch's algorithm, say that Fitch solves a related binary case, but the assigned algorithm and the recurrence we implemented are Sankoff's.
