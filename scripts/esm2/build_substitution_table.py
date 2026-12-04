#!/usr/bin/env python3
"""
build_substitution_table.py

List the substitutions of every contig region against its own nearest reference.

Each contig is compared to its nearest reference rather than to a consensus, as a
consensus across Quang Binh, Aedes flavivirus, Karumba and the rest means nothing.

Inputs:
    --regions     REGION=FASTA pairs, the regions kept by extract_e_ns5_regions.py
    --references  reference_polyproteins.faa from fetch_reference_peptides.py
    --peptides    reference_peptides.tsv from fetch_reference_peptides.py
    --coverage    region_coverage.tsv, read for the reference each contig was cut against

Outputs:
    --out-templates      reference_regions.faa, the reference regions scoring masks
    --out-substitutions  substitutions.tsv, a row per substitution with its position
"""

import argparse
import csv
import sys

from Bio.Align import PairwiseAligner, substitution_matrices

# Set the residues a substitution may involve, which leaves out stops and ambiguity codes
AA = "ACDEFGHIKLMNPQRSTVWY"


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def clean(seq):
    return "".join(c if c in AA else "X" for c in seq)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions", nargs="+", required=True, metavar="REGION=FASTA")
    parser.add_argument("--references", required=True)
    parser.add_argument("--peptides", required=True)
    parser.add_argument("--coverage", required=True)
    parser.add_argument("--out-templates", required=True)
    parser.add_argument("--out-substitutions", required=True)
    args = parser.parse_args()

    references = read_fasta(args.references)

    bounds = {}
    with open(args.peptides) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["accession"], row["region"])
            start, end = int(row["prot_start"]), int(row["prot_end"])
            if key in bounds:
                start = min(start, bounds[key][0])
                end = max(end, bounds[key][1])
            bounds[key] = (start, end)

    mapped_to, cluster = {}, {}
    with open(args.coverage) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapped_to[(row["contig"], row["region"])] = row["reference"]
            cluster[row["contig"]] = row["cluster"]

    # Step 1: rebuild the reference region sequences that the contigs were cut against
    templates = {}
    for (accession, region), (start, end) in bounds.items():
        if accession in references:
            templates[(accession, region)] = references[accession][start - 1:end]

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"

    # Step 2: align each contig region to its reference region and record mismatches
    rows, used_templates = [], set()
    for spec in args.regions:
        region, _, path = spec.partition("=")
        for contig, seq in sorted(read_fasta(path).items()):
            accession = mapped_to[(contig, region)]
            template = templates.get((accession, region))
            if template is None:
                print("no template for", contig, region, file=sys.stderr)
                continue
            used_templates.add((accession, region))

            alignment = aligner.align(clean(template), clean(seq))[0]
            identical = total = 0
            for (t0, t1), (q0, q1) in zip(alignment.aligned[0], alignment.aligned[1]):
                for offset in range(t1 - t0):
                    ref_aa = template[t0 + offset]
                    contig_aa = seq[q0 + offset]
                    if ref_aa not in AA or contig_aa not in AA:
                        continue
                    total += 1
                    if ref_aa == contig_aa:
                        identical += 1
                    else:
                        rows.append([contig, cluster[contig], region, accession,
                                     t0 + offset + 1, ref_aa, contig_aa])
            if total:
                print("%s %s %s identity %.3f over %d aa"
                      % (contig, region, accession, identical / total, total), file=sys.stderr)

    # Step 3: write the templates that scoring needs, and the substitution list
    with open(args.out_templates, "w") as handle:
        for accession, region in sorted(used_templates):
            handle.write(">%s|%s\n%s\n" % (accession, region, templates[(accession, region)]))

    with open(args.out_substitutions, "w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "cluster", "region", "reference",
                         "ref_position", "ref_aa", "contig_aa"])
        writer.writerows(rows)

    print("templates:", len(used_templates), "substitutions:", len(rows), file=sys.stderr)


if __name__ == "__main__":
    main()
