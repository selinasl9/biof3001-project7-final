#!/usr/bin/env python3
"""
fetch_reference_peptides.py

Fetch the polyprotein and the E / NS5 boundaries of every nearest reference in the table.

The boundaries come from the GenBank mat_peptide features, which only some records carry.

Inputs:
    --annotation  contig_annotation_full.tsv, read for its nearest_reference column

Outputs:
    --out-faa       reference_polyproteins.faa, the longest CDS translation per accession
    --out-peptides  reference_peptides.tsv, accession, region, product, protein start/end
"""

import argparse
import csv
import re
import sys
import time
import urllib.parse
import urllib.request

# Set the NCBI endpoint + the name patterns, as records call the same peptide different things
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

WANTED = {
    "E": [r"\benvelope\b", r"^E$", r"\bprotein E\b"],
    "NS5": [r"\bNS5\b", r"\bnonstructural protein 5\b", r"\bRNA-dependent RNA polymerase\b"],
}


def fetch_genbank(accessions):
    # Ask for every record in one request, as NCBI would rather not have fourteen
    query = urllib.parse.urlencode(
        {"db": "nuccore", "id": ",".join(accessions), "rettype": "gbwithparts", "retmode": "text"}
    )
    with urllib.request.urlopen(EUTILS + "?" + query, timeout=300) as handle:
        return handle.read().decode()


def split_records(text):
    records, current = [], []
    for line in text.splitlines():
        current.append(line)
        if line.startswith("//"):
            records.append("\n".join(current))
            current = []
    return records


def parse_record(text):
    """Return the accession, the longest CDS translation and the mature peptides."""
    accession = None
    for line in text.splitlines():
        if line.startswith("VERSION"):
            accession = line.split()[1]
            break

    features = []
    key = loc = None
    quals = {}
    current_qual = None
    for line in text.splitlines():
        if re.match(r"^ {5}\S", line):
            if key:
                features.append((key, loc, quals))
            parts = line.split(None, 1)
            key, loc = parts[0], parts[1].strip() if len(parts) > 1 else ""
            quals, current_qual = {}, None
        elif re.match(r"^ {21}/", line):
            name, _, value = line.strip()[1:].partition("=")
            quals[name] = value.strip('"')
            current_qual = name
        elif re.match(r"^ {21}", line) and current_qual:
            quals[current_qual] = quals[current_qual] + line.strip().rstrip('"')
        elif line.startswith("ORIGIN") or line.startswith("//"):
            if key:
                features.append((key, loc, quals))
            key = None
    return accession, features


def cds_span(loc):
    numbers = [int(n) for n in re.findall(r"\d+", loc)]
    if not numbers:
        return None
    return min(numbers), max(numbers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--out-faa", required=True)
    parser.add_argument("--out-peptides", required=True)
    args = parser.parse_args()

    # Step 1: collect the distinct reference accessions
    accessions = []
    with open(args.annotation) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            acc = row["nearest_reference"].strip()
            if acc and acc not in accessions:
                accessions.append(acc)
    print("references:", len(accessions), file=sys.stderr)

    # Step 2: fetch the GenBank records
    text = fetch_genbank(accessions)
    time.sleep(0.5)

    # Step 3: for each record keep the longest polyprotein CDS and its peptides
    proteins, peptides = {}, []
    for record in split_records(text):
        accession, features = parse_record(record)
        if accession is None:
            continue

        best = None
        for key, loc, quals in features:
            if key != "CDS" or "translation" not in quals:
                continue
            seq = re.sub(r"\s+", "", quals["translation"])
            if best is None or len(seq) > len(best[0]):
                best = (seq, cds_span(loc))
        if best is None:
            print("no CDS translation for", accession, file=sys.stderr)
            continue
        proteins[accession] = best[0]
        cds_start = best[1][0]

        for key, loc, quals in features:
            if key != "mat_peptide":
                continue
            name = quals.get("product", "")
            span = cds_span(loc)
            if span is None:
                continue
            # Convert the nucleotide span to protein coordinates in the polyprotein
            prot_start = (span[0] - cds_start) // 3 + 1
            prot_end = (span[1] - cds_start + 1) // 3
            for region, patterns in WANTED.items():
                if any(re.search(p, name, re.I) for p in patterns):
                    peptides.append((accession, region, name, prot_start, prot_end))

    # Step 4: write the polyproteins and the peptide table
    with open(args.out_faa, "w") as handle:
        for accession, seq in proteins.items():
            handle.write(">%s\n" % accession)
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")

    with open(args.out_peptides, "w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "region", "product", "prot_start", "prot_end"])
        for row in sorted(peptides):
            writer.writerow(row)

    have = {a for a, r, *_ in peptides}
    print("polyproteins:", len(proteins), "with peptides:", len(have), file=sys.stderr)
    for accession in accessions:
        regions = sorted({r for a, r, *_ in peptides if a == accession})
        print("  %s %s %s" % (accession, len(proteins.get(accession, "")), regions or "NO PEPTIDES"),
              file=sys.stderr)


if __name__ == "__main__":
    main()
