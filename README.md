# Implementing Sankoff's Algorithm for Ancestral State Reconstruction

**Course:** CS 466, Introduction to Bioinformatics, University of Illinois Urbana-Champaign  
**Instructor:** Professor Mohammed El-Kebir  
**Team:** Pranay Karpuram (pranayk2@illinois.edu), Rohit Datta (rohit7@illinois.edu)

This repository implements Sankoff's algorithm for the Small Maximum Parsimony Problem from Lecture 14. The phylogenetic tree is an input. The program assigns character states to the internal nodes of that fixed tree. It does not search for a tree topology.

The submitted proposal is in `proposal/CS_466_project.pdf`.

## Biological motivation

A character is a discrete feature that can be observed at the leaves of a phylogeny. The feature might be a morphological trait, the presence or absence of a mutation, or a nucleotide. The states of a character are the values it can take. Parsimony prefers an evolutionary history that explains the observed leaf states with as few changes as possible.

In the cancer setting discussed in Lecture 14, the leaves can be tumor samples and a character can record whether a mutation is present. The same small-parsimony problem also applies to species trees with nucleotide characters. In either case, the algorithm returns a most parsimonious assignment under the chosen cost. That assignment is not automatically the true historical one.

## The Small Maximum Parsimony Problem

Lecture 14 separates two problems.

The **small** problem gives both an \(m \times n\) character matrix and a rooted tree \(T\) with \(m\) leaves. The task is to label the internal vertices so that the total cost of changes on the edges is minimized.

The **large** problem gives only the character matrix and asks for the tree as well. This project solves the small problem. Characters are independent, so each column is solved on its own and the scores are added.

For the cost used in lecture, a change between two different states costs 1 and a match costs 0. The parsimony score of a labeling is the number of edges whose endpoints have different states.

## Sankoff's recurrence

Let \(\sigma(v)\) be the observed state of a leaf \(v\), let \(\Sigma\) be the alphabet, and let \(\delta(v)\) be the set of children of \(v\). Lecture 14 defines

\[
c(s, t) =
\begin{cases}
0 & \text{if } s = t, \\
1 & \text{if } s \neq t,
\end{cases}
\]

and \(\mu(v, s)\) as the minimum number of changes in the subtree rooted at \(v\) when \(v\) is assigned state \(s\):

\[
\mu(v, s) =
\begin{cases}
\infty & \text{if } v \text{ is a leaf and } s \neq \sigma(v), \\
0 & \text{if } v \text{ is a leaf and } s = \sigma(v), \\
\sum_{w \in \delta(v)} \min_{t \in \Sigma} \bigl(c(s, t) + \mu(w, t)\bigr) & \text{if } v \text{ is not a leaf.}
\end{cases}
\]

The parsimony score of the character is \(\min_s \mu(\mathrm{root}, s)\).

The value \(\mu(v, s)\) depends only on the subtree of \(v\) and on the state at \(v\). Once the children have been solved, each candidate state at \(v\) requires checking all \(k\) states at each child. Filling the tables bottom-up therefore gives the optimal score. Filling a full assignment by hand would instead try \(k^{I}\) labelings of the \(I\) internal nodes.

Traceback recovers one optimal labeling:

1. At the root, choose a state \(s\) with \(\mu(\mathrm{root}, s)\) equal to the minimum. If several states tie, the earliest state in the alphabet is kept. For binary characters that is 0 before 1.
2. Given the state chosen at a parent, choose a state \(t\) at each child that minimizes \(c(s, t) + \mu(\mathrm{child}, t)\), again breaking ties by alphabet order.
3. An edge is a change when the two chosen states differ.

Several internal labelings can share the same score. The program returns one of them.

## Installation

Use Python 3.10 or later (tested with Python 3.12). The Sankoff implementation uses the standard library. Matplotlib draws the figures and Biopython 1.88 provides an independent parsimony check.

```bash
python3 -m pip install -r requirements.txt
```

Run the commands below from the repository root.

## Example

The tree in `data/example_tree.nwk` is

```text
((A,B)X,(C,D)Y)Root;
```

`data/example_characters.csv` gives three binary characters:

```text
taxon,mut1,mut2,mut3
A,0,1,0
B,0,1,1
C,1,0,0
D,1,0,1
```

```bash
python3 sankoff.py --tree data/example_tree.nwk --characters data/example_characters.csv
```

For `mut1` the leaves are 0, 0, 1, 1. One optimal labeling is Root = 0, X = 0, Y = 1, with a single change on the edge from Root to Y. The score is 1. The full program output, including the DP tables from `--show-dp`, is saved in `results/example_output.txt`. The three character scores are 1, 1, and 2, so the total score is 4.

```bash
python3 sankoff.py --tree data/example_tree.nwk --characters data/example_characters.csv --show-dp
python3 visualize.py
```

`visualize.py` writes `results/example_tree.png`, which draws the `mut1` labeling and marks the changed edge in red.

For `mut1`, both Root = 0 and Root = 1 achieve score 1. Exhaustive enumeration finds exactly two optimal labelings. The tie-break keeps Root = 0, which is the labeling above. The other optimum is Root = 1, X = 0, Y = 1, with the change on Root to X instead.

## Input

- The tree is a rooted binary Newick string. Internal nodes may be unnamed; they are then called N1, N2, and so on. Branch lengths are ignored. A node with a child count other than 2 is rejected.
- The character file is a CSV. The first column is `taxon`. Every other column is one character.
- The default alphabet is `{0, 1}`. `--alphabet dna` uses `{A, C, G, T}` with the same unit cost.
- Every leaf name must appear in the matrix, and every matrix row must be a leaf.

## Tests

```bash
python3 -m unittest discover -s tests -v
```

The suite covers:

- all leaves in state 0, and all leaves in state 1
- one necessary change, including the four-leaf example above
- a character that requires two changes
- a matrix with several characters
- a case with two equally good labelings
- traceback reproducing the leaf states and the DP score
- agreement with exhaustive search on random trees of 4, 5, and 6 leaves (seed 466)
- the 152 variable COX2 columns, each checked against exhaustive search

The exhaustive checker tries every internal labeling, scores it by counting changed edges, and compares the minimum with Sankoff. It is only used on small trees.

On the random instances, the Sankoff score also never exceeded the number of flips in the simulated history. That history is one feasible labeling, so the optimal score cannot be larger.

## Simulated experiments

`simulate.py` builds a random rooted binary tree by repeatedly joining two random subtrees. Each binary character starts at state 0 at the root. Along every edge, the state flips with probability 0.2. The leaf values are the observed matrix. The random stream uses seed 466.

```bash
python3 experiments.py
```

The timing run uses 4, 8, 16, and 32 leaves and 10, 50, and 100 characters. Each timing is repeated 5 times and the median is stored. Data generation is outside the timer. Trees and the 10-character matrices are written to `data/simulated/`. The table and plot are `results/runtime.csv` and `results/runtime.png`.

Median runtime in seconds:

| Leaves | Nodes | 10 characters | 50 characters | 100 characters |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 7 | 0.000056 | 0.000321 | 0.000596 |
| 8 | 15 | 0.000116 | 0.000626 | 0.001196 |
| 16 | 31 | 0.000250 | 0.001246 | 0.002512 |
| 32 | 63 | 0.000555 | 0.002605 | 0.005146 |

For 100 characters, doubling the number of leaves about doubles the median time (0.000596, 0.001196, 0.002512, 0.005146). At 32 leaves, going from 10 to 100 characters multiplies the median by about 9.3. That is the expected linear trend in the number of nodes and the number of characters. The smallest timings are noisy: at 4 leaves and 100 characters the five repeats ranged from 0.000512 to 0.001203 seconds. These are wall-clock times around a few milliseconds of Python, not a fitted curve.

The same runs compare the parsimony score with the number of simulated flips. The score was always at most the number of flips. It was often strictly smaller, because a later flip can reverse an earlier one and a more parsimonious labeling need not be the simulated one. On the 32-leaf, 100-character instance, the mean score was 7.96 and the mean number of simulated flips was 12.24. The parsimony score was strictly smaller for 96 of the 100 characters.

## Time complexity

For one character, every node is processed once. A binary node has two children, and for each of the \(k\) candidate states the algorithm checks \(k\) states at each child. Over \(n\) nodes and \(m\) characters the time is

\[
O(nmk^2).
\]

In the binary experiments \(k = 2\), and a rooted binary tree with \(\ell\) leaves has \(n = 2\ell - 1\) nodes. The work is therefore linear in the number of leaves and in the number of characters. Exhaustive search is exponential in the number of internal nodes and is not the algorithm being timed.

## Biological demonstration

By default, `biological.py` uses the saved variable sites from these four RefSeq mitochondrial COX2 sequences.

| Name | Organism | Accession | COX2 location | Protein id |
| --- | --- | --- | --- | --- |
| Human | *Homo sapiens* | NC_012920.1 | 7586..8269 | YP_003024029.1 |
| Chimpanzee | *Pan troglodytes* | NC_001643.1 | 7003..7686 | NP_008189.1 |
| Gorilla | *Gorilla gorilla gorilla* | NC_011120.1 | 7009..7692 | YP_002120662.1 |
| Orangutan | *Pongo abelii* | NC_002083.1 | 7023..7706 | NP_007838.1 |

Each COX2 CDS is 684 nucleotides, and the sequences were checked against the NCBI subsequence for those coordinates. Ungapped identity is 619/684 between human and chimpanzee and 585/684 between human and orangutan. Position \(i\) is used as one character. COX1 was not used: on these same records its CDS lengths are 1542, 1542, 1537, and 1551, so those columns are not an obvious alignment. Details are in `data/biological/sources.txt`.

The fixed tree, which this program does not infer, is

```text
(((Human,Chimpanzee)HC,Gorilla)HCG,Orangutan)Root;
```

Orangutan is the outgroup, then gorilla, then the human-chimpanzee pair. Of the 684 columns, 152 vary. Their total parsimony score is 172. Constant columns would add 0.

COX2 position 42 has states C, C, T, T. Sankoff and exhaustive search both give score 1, and there is one optimal labeling: Root = T, HCG = T, HC = C, with the only change on the edge from HCG to HC. The figure is `results/biological_tree.png`. Every variable column's Sankoff score matches exhaustive search.

### Reproduce the COX2 results

Run both commands from the repository root. They work offline after installation.

```bash
python3 biological.py
python3 check_biopython.py
```

- `biological.py` prints the counts and writes `results/biological_summary.txt`. The returned labeling has **152 transitions** (A ↔ G or C ↔ T) and **20 transversions**. These are changes on tree edges across all sites. They add up to the unit-cost score of **172**. Other optimal labelings can differ.
- `check_biopython.py` reads the same Newick tree with `rooted=True` and scores all **684** positions in `cox2.fasta` using [Biopython’s Fitch scorer](https://biopython.org/wiki/Phylo) without a cost matrix. It checks the variable-site CSV against the FASTA and compares the scores with our Sankoff implementation. Both totals are **172** and all **152** variable sites agree. A mismatch exits with an error. The script also counts variable third positions (128) and translates the four codons ending at site 225 using the vertebrate mitochondrial code (all leucine).

Only use `python3 biological.py --download` to refresh the inputs from NCBI. It rewrites the FASTA, variable-site matrix and `sources.txt`.

## Repository layout

```text
sankoff.py            algorithm, Newick parser, CSV reader
simulate.py           random trees and binary characters
visualize.py          tree figure for one character
experiments.py        runtime table and plot
biological.py         COX2 demonstration and substitution counts
check_biopython.py    comparison with Biopython Fitch scores
tests/test_sankoff.py
data/                 example, simulated, and COX2 inputs
results/              figures, timings, and text output
proposal/             submitted project proposal
```

## Limitations

- The tree must be rooted and binary, and it is never inferred.
- The cost is the unit cost from Lecture 14. A general substitution matrix is not supported.
- When several labelings are optimal, only one is returned.
- Maximum parsimony treats every change as equally costly and prefers the history with the fewest changes. It is not a probability model, and a tied or more parsimonious labeling can differ from the true history. The simulation comparison above is an example.
- The COX2 demo is four species and one gene. We assume corresponding positions line up without gaps. Equal sequence lengths alone do not establish this.

Presentation notes for the December 4 talk are in `PRESENTATION_NOTES.md`.
