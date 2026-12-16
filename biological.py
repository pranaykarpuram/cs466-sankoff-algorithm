"""
Small biological demonstration on real COX2 coding sequences.

By default the script scores the saved COX2 variable sites. The optional
--download flag refreshes the inputs from four NCBI RefSeq records.
We assume that corresponding CDS positions align without gaps.
Sankoff's recurrence is then run with alphabet {A, C, G, T} and the unit
cost c(s, t) from Lecture 14.

The species tree is fixed. This script does not infer the tree.
"""

import json
import os
import time
import urllib.parse
import urllib.request

from sankoff import (
    exhaustive_min_score,
    leaves_of,
    load_characters,
    parse_newick,
    preorder,
    sankoff_characters,
    to_newick,
)
from visualize import draw_tree


# RefSeq mitochondrial genomes. The script checks the organism name NCBI returns.
ACCESSIONS = [
    ("Human", "NC_012920.1", "Homo sapiens"),
    ("Chimpanzee", "NC_001643.1", "Pan troglodytes"),
    ("Gorilla", "NC_011120.1", "Gorilla gorilla gorilla"),
    ("Orangutan", "NC_002083.1", "Pongo abelii"),
]

DNA = ("A", "C", "G", "T")
TREE_NEWICK = "(((Human,Chimpanzee)HC,Gorilla)HCG,Orangutan)Root;"
EMAIL = "pranayk2@illinois.edu"
TOOL = "cs466-sankoff"


def ncbi_get(url):
    request = urllib.request.Request(url, headers={"User-Agent": TOOL + " (" + EMAIL + ")"})
    with urllib.request.urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8")


def efetch(accession, rettype, extra=None):
    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": rettype,
        "retmode": "text",
        "tool": TOOL,
        "email": EMAIL,
    }
    if extra:
        params.update(extra)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(params)
    return ncbi_get(url)


def esummary(accession):
    params = {
        "db": "nuccore",
        "id": accession,
        "retmode": "json",
        "tool": TOOL,
        "email": EMAIL,
    }
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(params)
    payload = json.loads(ncbi_get(url))
    result = payload["result"]
    uid = result["uids"][0]
    return result[uid]


def split_fasta(text):
    records = []
    header = None
    chunks = []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header = line[1:].strip()
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def header_field(header, key):
    token = "[" + key + "="
    start = header.find(token)
    if start < 0:
        return None
    start += len(token)
    end = header.find("]", start)
    if end < 0:
        return None
    return header[start:end]


def fetch_range(accession, location):
    """Ask NCBI for the same CDS coordinates and compare against fasta_cds_na."""
    text = location.strip()
    complement = False
    if text.startswith("complement(") and text.endswith(")"):
        complement = True
        text = text[len("complement("):-1]
    if ".." not in text or "join" in text:
        raise ValueError("Cannot check location " + location)
    start_text, end_text = text.split("..")
    start = int(start_text.replace("<", "").replace(">", ""))
    end = int(end_text.replace("<", "").replace(">", ""))
    extra = {"seq_start": str(min(start, end)), "seq_stop": str(max(start, end))}
    if complement or start > end:
        extra["strand"] = "2"
    fasta = efetch(accession, "fasta", extra)
    records = split_fasta(fasta)
    if len(records) != 1:
        raise ValueError("Expected one subsequence for " + accession)
    return records[0][1]


def download_cox1():
    folder = "data/biological"
    os.makedirs(folder, exist_ok=True)
    records = []

    for name, accession, expected_organism in ACCESSIONS:
        print("Downloading " + accession + " (" + name + ")")
        summary = esummary(accession)
        organism = summary.get("organism", "")
        title = summary.get("title", "")
        version = summary.get("accessionversion", accession)
        time.sleep(0.5)
        if organism != expected_organism:
            raise ValueError(
                accession + " has organism '" + organism
                + "', expected '" + expected_organism + "'"
            )

        cds_text = efetch(accession, "fasta_cds_na")
        time.sleep(0.5)
        chosen = None
        cox1_length = None
        for header, seq in split_fasta(cds_text):
            gene = header_field(header, "gene")
            if gene in ("COX1", "MT-CO1", "COI", "CO1"):
                cox1_length = len(seq)
            if gene in ("COX2", "MT-CO2", "COII", "CO2") and chosen is None:
                chosen = (header, seq, gene)
        if chosen is None:
            raise ValueError("No COX2 CDS in " + accession)

        header, seq, gene = chosen
        location = header_field(header, "location")
        product = header_field(header, "protein")
        protein_id = header_field(header, "protein_id")
        checked = fetch_range(accession, location)
        time.sleep(0.5)
        if checked != seq:
            raise ValueError(
                "CDS sequence for " + accession
                + " does not match the NCBI subsequence at " + location
            )

        records.append({
            "name": name,
            "accession": version,
            "organism": organism,
            "title": title,
            "gene": gene,
            "location": location,
            "product": product,
            "protein_id": protein_id,
            "header": header,
            "sequence": seq,
            "cox1_length": cox1_length,
        })

    lengths = [len(item["sequence"]) for item in records]
    if len(set(lengths)) != 1:
        path = os.path.join(folder, "sources.txt")
        with open(path, "w") as handle:
            handle.write("COX2 sequences were downloaded but do not have equal length.\n")
            for item in records:
                handle.write(item["name"] + " " + item["accession"] + " length " + str(len(item["sequence"])) + "\n")
        raise ValueError("COX2 sequences have different lengths: " + str(lengths))

    fasta_path = os.path.join(folder, "cox2.fasta")
    with open(fasta_path, "w") as handle:
        for item in records:
            handle.write(">" + item["name"] + " " + item["header"] + "\n")
            seq = item["sequence"]
            for start in range(0, len(seq), 70):
                handle.write(seq[start:start + 70] + "\n")

    sources_path = os.path.join(folder, "sources.txt")
    with open(sources_path, "w") as handle:
        handle.write("COX2 coding sequences from NCBI RefSeq nucleotide records.\n")
        handle.write("Retrieved with E-utilities (rettype=fasta_cds_na) and checked against seq_start/seq_stop.\n")
        handle.write("COX1 was not used. Its annotated CDS lengths on these same records are:\n")
        for item in records:
            handle.write("  " + item["name"] + ": " + str(item["cox1_length"]) + "\n")
        handle.write("Those lengths differ, so COX1 columns are not an obvious alignment.\n\n")
        for item in records:
            handle.write(item["name"] + "\n")
            handle.write("  organism: " + item["organism"] + "\n")
            handle.write("  accession: " + item["accession"] + "\n")
            handle.write("  definition: " + item["title"] + "\n")
            handle.write("  gene: " + item["gene"] + "\n")
            handle.write("  product: " + str(item["product"]) + "\n")
            handle.write("  protein_id: " + str(item["protein_id"]) + "\n")
            handle.write("  location: " + str(item["location"]) + "\n")
            handle.write("  length: " + str(len(item["sequence"])) + "\n\n")
        handle.write("Fixed tree: " + TREE_NEWICK + "\n")
        handle.write("Orangutan is the outgroup, then gorilla, then the human-chimpanzee pair.\n")
        handle.write("This species tree is an input. Sankoff's algorithm does not infer it.\n\n")
        handle.write("The four coding sequences have the same length and contain no gaps.\n")
        handle.write("Position i in each sequence is the i-th nucleotide of the annotated COX2 CDS.\n")
        handle.write("Columns in which all four nucleotides agree are omitted from the character matrix.\n\n")
        handle.write("Ungapped identity:\n")
        for line in pairwise_identity(records):
            handle.write("  " + line + "\n")

    tree_path = os.path.join(folder, "tree.nwk")
    with open(tree_path, "w") as handle:
        handle.write(TREE_NEWICK + "\n")

    write_variable_sites(records)
    print("Wrote " + fasta_path)
    return records


def pairwise_identity(records):
    length = len(records[0]["sequence"])
    lines = []
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            matches = 0
            left = records[i]["sequence"]
            right = records[j]["sequence"]
            for index in range(length):
                if left[index] == right[index]:
                    matches += 1
            lines.append(
                records[i]["name"] + " vs " + records[j]["name"] + ": "
                + str(matches) + "/" + str(length)
            )
    return lines


def write_variable_sites(records):
    length = len(records[0]["sequence"])
    for item in records:
        if len(item["sequence"]) != length:
            raise ValueError("Sequence lengths do not match")

    columns = []
    for index in range(length):
        bases = [item["sequence"][index] for item in records]
        if any(base not in DNA for base in bases):
            continue
        if len(set(bases)) > 1:
            columns.append(index)

    path = "data/biological/variable_sites.csv"
    with open(path, "w") as handle:
        header = ["taxon"]
        for index in columns:
            header.append("site_" + str(index + 1))
        handle.write(",".join(header) + "\n")
        for item in records:
            row = [item["name"]]
            for index in columns:
                row.append(item["sequence"][index])
            handle.write(",".join(row) + "\n")
    print("Variable COX2 columns: " + str(len(columns)))
    return columns


def choose_site(character_names, taxa, leaf_names):
    """Prefer a column split 2/2, which is more interesting than a single difference."""
    fallback = 0
    for index, name in enumerate(character_names):
        counts = {}
        for leaf in leaf_names:
            state = taxa[leaf][index]
            counts[state] = counts.get(state, 0) + 1
        if sorted(counts.values()) == [2, 2]:
            return index
    return fallback


def count_substitutions(results):
    """Count changes on edges in the one optimal labeling returned per site."""
    transitions = 0
    transversions = 0
    for result in results:
        for _, _, before, after in result["changes"]:
            if (before + after) in ("AG", "GA", "CT", "TC"):
                transitions += 1
            else:
                transversions += 1
    return transitions, transversions


def analyze():
    tree_path = "data/biological/tree.nwk"
    csv_path = "data/biological/variable_sites.csv"
    if not os.path.exists(csv_path) or not os.path.exists(tree_path):
        raise SystemExit("Biological data is not available. Run: python biological.py --download")

    with open(tree_path) as handle:
        root = parse_newick(handle.read())
    character_names, taxa = load_characters(csv_path, DNA)
    results, total = sankoff_characters(root, taxa, DNA)
    transitions, transversions = count_substitutions(results)
    if transitions + transversions != total:
        raise ValueError("Traceback changes do not sum to the unit-cost score")
    leaf_names = [leaf.name for leaf in leaves_of(root)]
    chosen = choose_site(character_names, taxa, leaf_names)
    chosen_name = character_names[chosen]
    chosen_result = results[chosen]

    column = {name: taxa[name][character_names.index(chosen_name)] for name in leaf_names}
    brute, count = exhaustive_min_score(root, column, DNA)

    os.makedirs("results", exist_ok=True)
    figure_path = "results/biological_tree.png"
    figure_label = "COX2 " + chosen_name.replace("site_", "position ")
    draw_tree(
        root, chosen_result["assignment"], chosen_result["score"], figure_label, figure_path
    )

    summary_path = "results/biological_summary.txt"
    lines = []
    lines.append("COX2 small parsimony on a fixed great-ape tree")
    lines.append("Tree: " + to_newick(root) + ";")
    lines.append("Alphabet: A, C, G, T")
    lines.append("Cost: c(s, t) = 0 if s = t, and 1 otherwise")
    lines.append("Variable columns: " + str(len(character_names)))
    lines.append("Total parsimony score over variable columns: " + str(total))
    lines.append("Transitions in the returned labeling: " + str(transitions))
    lines.append("Transversions in the returned labeling: " + str(transversions))
    lines.append("")
    lines.append("Displayed column: " + chosen_name)
    lines.append("Sankoff score: " + str(chosen_result["score"]))
    lines.append("Exhaustive minimum: " + str(brute))
    lines.append("Number of optimal internal labelings: " + str(count))
    lines.append("Scores agree: " + str(chosen_result["score"] == brute))
    lines.append("Assignment:")
    for node in preorder(root):
        lines.append("  " + node.name + ": " + str(chosen_result["assignment"][node.name]))
    lines.append("State changes:")
    if chosen_result["changes"]:
        for parent, child, before, after in chosen_result["changes"]:
            lines.append("  " + parent + " -> " + child + " (" + before + " -> " + after + ")")
    else:
        lines.append("  none")
    lines.append("")
    lines.append("Constant columns were not included. Their parsimony score is 0.")
    lines.append("The labeling minimizes changes under unit cost. It is not a claim about the true history.")
    text = "\n".join(lines) + "\n"
    with open(summary_path, "w") as handle:
        handle.write(text)
    print(text)
    print("Wrote " + figure_path)
    print("Wrote " + summary_path)


def main():
    import sys
    if "--download" in sys.argv:
        download_cox1()
    analyze()


if __name__ == "__main__":
    main()
