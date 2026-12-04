#!/usr/bin/env python3
"""
extract_e_ns5_regions.py

Translate every contig polyprotein and cut the E and NS5 regions out of it.

A reference without mat_peptide boundaries borrows them from the closest annotated one.
A region is kept only where it covers most of the reference peptide and holds no stop.

Inputs:
    --contigs     allmembers_c0-27.fa, the 121 contigs of clusters 0-27
    --annotation  contig_annotation_full.tsv, read for contig, cluster, nearest_reference
    --references  reference_polyproteins.faa from fetch_reference_peptides.py
    --peptides    reference_peptides.tsv from fetch_reference_peptides.py

Outputs:
    region_E.faa          the E region of every contig that yields one
    region_NS5.faa        the NS5 region of every contig that yields one
    region_coverage.tsv   per contig and region, the length, the coverage + the outcome

All three are written under --out-prefix.
"""

import argparse
import csv
import sys

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

# Set the regions to cut + how much of the reference peptide one has to cover to be kept
REGIONS = ["E", "NS5"]
MIN_COVERAGE = 0.80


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


def make_aligner(free_ends):
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"
    if free_ends:
        # The contig is partial, so do not charge for the unaligned reference ends
        aligner.target_end_gap_score = 0.0
        aligner.query_end_gap_score = 0.0
    return aligner


def clean(seq):
    # BLOSUM62 has no entry for a stop or an ambiguity code
    return "".join(c if c in "ACDEFGHIKLMNPQRSTVWY" else "X" for c in seq)


def coordinate_map(aligner, target, query):
    """Return {position in target: position in query}, both 1-based."""
    alignment = aligner.align(clean(target), clean(query))[0]
    mapping = {}
    for (t0, t1), (q0, q1) in zip(alignment.aligned[0], alignment.aligned[1]):
        for offset in range(t1 - t0):
            mapping[t0 + offset + 1] = q0 + offset + 1
    return mapping


def span_in_query(mapping, start, end):
    """Return the first and last mapped position of a target span + the fraction mapped."""
    hits = [mapping[p] for p in range(start, end + 1) if p in mapping]
    if not hits:
        return None, None, 0.0
    return min(hits), max(hits), len(hits) / (end - start + 1)


def translate_frames(nt):
    """Return every reading frame, keeping stops as * so they can be counted later."""
    frames = []
    seq = Seq(nt.upper().replace("-", "").replace("N", "N"))
    for strand, s in (("+", seq), ("-", seq.reverse_complement())):
        for offset in range(3):
            trimmed = s[offset:]
            trimmed = trimmed[: len(trimmed) // 3 * 3]
            frames.append(("%s%d" % (strand, offset + 1), str(trimmed.translate())))
    return frames


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--references", required=True)
    parser.add_argument("--peptides", required=True)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    contigs = read_fasta(args.contigs)
    references = read_fasta(args.references)

    nearest, cluster = {}, {}
    with open(args.annotation) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            nearest[row["contig"]] = row["nearest_reference"].strip()
            cluster[row["contig"]] = row["cluster"]

    bounds = {}
    with open(args.peptides) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["accession"], row["region"])
            start, end = int(row["prot_start"]), int(row["prot_end"])
            # A record can list several peptides for one region, so take the widest span
            if key not in bounds:
                bounds[key] = [start, end]
            else:
                bounds[key][0] = min(bounds[key][0], start)
                bounds[key][1] = max(bounds[key][1], end)

    annotated = sorted({a for a, _ in bounds})
    print("references with peptide annotation:", len(annotated), file=sys.stderr)

    # Step 1: give the unannotated references boundaries by transfer from an annotated one
    strict = make_aligner(free_ends=False)
    for accession in references:
        if any((accession, region) in bounds for region in REGIONS):
            continue
        best, best_score = None, None
        for other in annotated:
            score = strict.score(clean(references[other]), clean(references[accession]))
            if best_score is None or score > best_score:
                best, best_score = other, score
        mapping = coordinate_map(strict, references[best], references[accession])
        for region in REGIONS:
            if (best, region) not in bounds:
                continue
            start, end = bounds[(best, region)]
            lo, hi, frac = span_in_query(mapping, start, end)
            if lo is None or frac < 0.5:
                continue
            bounds[(accession, region)] = [lo, hi]
        print("transferred boundaries: %s from %s" % (accession, best), file=sys.stderr)

    # Step 2: pick the reading frame of each contig against its nearest reference
    loose = make_aligner(free_ends=True)
    proteins, frames_used = {}, {}
    for name, nt in contigs.items():
        reference = references.get(nearest.get(name, ""))
        if reference is None:
            continue
        best, best_score = None, None
        for label, protein in translate_frames(nt):
            if len(protein) < 200:
                continue
            score = loose.score(clean(reference), clean(protein))
            if best_score is None or score > best_score:
                best, best_score = (label, protein), score
        if best is None:
            continue
        frames_used[name], proteins[name] = best[0], best[1]

    print("contigs translated:", len(proteins), "of", len(contigs), file=sys.stderr)

    # Step 3: map the reference E and NS5 spans onto each contig protein
    rows, kept = [], {region: {} for region in REGIONS}
    for name, protein in sorted(proteins.items()):
        accession = nearest[name]
        mapping = coordinate_map(loose, references[accession], protein)
        for region in REGIONS:
            if (accession, region) not in bounds:
                rows.append([name, cluster[name], region, accession, frames_used[name],
                             0, 0.0, 0, "no reference boundary"])
                continue
            start, end = bounds[(accession, region)]
            lo, hi, frac = span_in_query(mapping, start, end)
            if lo is None:
                rows.append([name, cluster[name], region, accession, frames_used[name],
                             0, 0.0, 0, "region absent from contig"])
                continue
            segment = protein[lo - 1:hi]
            stops = segment.count("*")
            reason = ""
            if frac < MIN_COVERAGE:
                reason = "coverage below %.0f%%" % (MIN_COVERAGE * 100)
            elif stops:
                reason = "%d internal stop codon(s)" % stops
            rows.append([name, cluster[name], region, accession, frames_used[name],
                         len(segment), round(frac, 3), stops, reason or "kept"])
            if not reason:
                kept[region][name] = segment

    # Step 4: write the regions and the coverage table
    for region in REGIONS:
        path = "%sregion_%s.faa" % (args.out_prefix, region)
        with open(path, "w") as handle:
            for name, segment in kept[region].items():
                handle.write(">%s\n%s\n" % (name, segment))
        print("%s kept %d of %d contigs" % (region, len(kept[region]), len(contigs)),
              file=sys.stderr)

    with open(args.out_prefix + "region_coverage.tsv", "w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "cluster", "region", "reference", "frame",
                         "region_aa", "reference_coverage", "internal_stops", "outcome"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
