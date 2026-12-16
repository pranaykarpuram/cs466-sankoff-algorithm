"""Compare our COX2 scores with Biopython's Fitch scorer using the saved data."""

from pathlib import Path

from Bio import AlignIO, Phylo, __version__
from Bio.Phylo.TreeConstruction import ParsimonyScorer

from sankoff import load_characters, parse_newick, sankoff_characters


DATA = Path(__file__).resolve().parent / "data" / "biological"
DNA = ("A", "C", "G", "T")


def main():
    # Biopython scores the full FASTA independently, including constant sites.
    tree_path = DATA / "tree.nwk"
    tree = Phylo.read(tree_path, "newick", rooted=True)
    alignment = AlignIO.read(DATA / "cox2.fasta", "fasta")
    scorer = ParsimonyScorer()  # Uses Fitch when no cost matrix is supplied.
    fitch = scorer.get_score(tree, alignment)
    length = alignment.get_alignment_length()
    print(f"Biopython {__version__} (Fitch), {length} positions: {fitch}")

    # Our CSV names each variable column by its 1-based FASTA position.
    names, taxa = load_characters(DATA / "variable_sites.csv", DNA)
    positions = [i for i in range(length) if len(set(alignment[:, i])) > 1]
    if names != [f"site_{i + 1}" for i in positions]:
        raise SystemExit("Variable positions differ between the CSV and FASTA.")
    for record in alignment:
        if taxa.get(record.id) != [record.seq[i] for i in positions]:
            raise SystemExit(f"CSV and FASTA disagree for {record.id}.")

    root = parse_newick(tree_path.read_text())
    results, total = sankoff_characters(root, taxa, DNA)
    print(f"Sankoff, {len(names)} variable sites: {total}")
    for i, result in zip(positions, results, strict=True):
        score = scorer.get_score(tree, alignment[:, i:i + 1])
        if score != result["score"]:
            raise SystemExit(f"Site {i + 1}: Fitch {score}, Sankoff {result['score']}")
    if fitch != total:
        raise SystemExit("Total scores differ.")
    print(f"All {len(names)} variable sites and both totals agree.")

    # FASTA indices start at zero. Position 225 ends the codon at bases 223-225.
    print("Variable third codon positions:", sum(i % 3 == 2 for i in positions))
    for record in alignment:
        codon = record.seq[222:225]
        print(f"{record.id} at 223-225: {codon} -> {codon.translate(table=2)}")


if __name__ == "__main__":
    main()
