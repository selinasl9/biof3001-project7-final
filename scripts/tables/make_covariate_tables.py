#!/usr/bin/env python3
"""
make_covariate_tables.py

Separate the effect of geography from the effect of host species, which the plain
Mantel tests cannot do because the two are confounded.

Inputs:
    VIRUS_TREE    the .treefile the figures are drawn from
    HOST_TREE     the host COI .treefile, tip names like Culex_pipiens|KX...
    ANNOTATION    contig_annotation.tsv

Outputs, all into OUTDIR:
    matrix_overlap.tsv      how many contigs carry all three distance matrices
    partial_mantel.tsv      virus vs geography holding host, and the other way round
    stratified_mantel.tsv   virus vs geography inside one host species, and inside China
    host_by_country.tsv     the host species x country counts, with Cramer's V

Both trees are read for branch lengths only, so support values do not matter here.
The partial test can only use the contigs that have a virus tip, coordinates and a host
in the COI tree, so matrix_overlap.tsv is written first and is the number to quote.
"""

import argparse
import csv
import math
import os
import random
import sys
from collections import Counter, defaultdict

sys.path.insert(0, __file__.rsplit("/", 2)[0])
from common import newick
from common.geography import parse_lat_lon
from common.palette import relabel_lineage

# Set the test settings + the thresholds, the same ones make_result_tables.py uses
# Each test reseeds, so a p value does not depend on which tests ran before it
PERMUTATIONS = 999
PERMUTATIONS_CRAMER = 9999
RANDOM_SEED = 1

MIN_SUBSET = 6
MIN_LOCATIONS = 3
STRATA_WANTED = 2

EARTH_RADIUS_KM = 6371.0

# The outgroup sits inside the Culex group on a single COI gene, so it is no use as a host
HOST_TREE_OUTGROUP = "Drosophila melanogaster"

# The China row repeats a test mantel_geography.tsv already reports, and the two p values
# differ in the third decimal because that script seeds once for the whole run
SEEDING_NOTE = ("same test as mantel_geography.tsv, where p is drawn under a single seed "
                "for all tests rather than one per test")


def pearson(x, y):
    """Return the Pearson correlation of two equal-length lists, 0 if either is flat."""
    n = len(x)
    mean_x, mean_y = sum(x) / n, sum(y) / n
    sd_x = math.sqrt(sum((a - mean_x) ** 2 for a in x))
    sd_y = math.sqrt(sum((b - mean_y) ** 2 for b in y))
    if not sd_x or not sd_y:
        return 0.0
    return sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y)) / (sd_x * sd_y)


def partial_correlation(r_ab, r_ac, r_bc):
    """Return the correlation of a and b with c held constant, 0 if c explains either fully."""
    denominator = math.sqrt((1 - r_ac ** 2) * (1 - r_bc ** 2))
    if denominator == 0:
        return 0.0
    return (r_ab - r_ac * r_bc) / denominator


def haversine_km(a, b):
    """Return the great-circle distance in km between two (latitude, longitude) pairs."""
    lat1, lon1 = map(math.radians, a)
    lat2, lon2 = map(math.radians, b)
    h = (math.sin((lat2 - lat1) / 2) ** 2
         + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2)
    return 2 * EARTH_RADIUS_KM * math.asin(math.sqrt(h))


def cramers_v(pairs):
    """Return Cramer's V for a contingency table given as (a, b) pairs, with chi-square."""
    n = len(pairs)
    observed = Counter(pairs)
    rows_a, rows_b = Counter(a for a, _ in pairs), Counter(b for _, b in pairs)

    chi2 = 0.0
    for a, count_a in rows_a.items():
        for b, count_b in rows_b.items():
            expected = count_a * count_b / n
            chi2 += (observed.get((a, b), 0) - expected) ** 2 / expected

    smaller = min(len(rows_a), len(rows_b))
    v = math.sqrt(chi2 / (n * (smaller - 1))) if smaller > 1 else 0.0
    return {"n": n, "levels_a": len(rows_a), "levels_b": len(rows_b),
            "chi2": chi2, "df": (len(rows_a) - 1) * (len(rows_b) - 1), "V": v}


def read_tree(path, clean):
    """Return {tip name: node} for a tree, names passed through `clean` first."""
    root = newick.parse(path)
    return {clean(tip["name"]): tip for tip in newick.tips(root)}


def virus_tip_name(name):
    """Strip MAFFT's _R_ prefix, which is all a virus tip name carries."""
    return name.replace("_R_", "")


def host_tip_name(name):
    """Turn a host tip "Culex_pipiens|KX..." into the annotation's "Culex pipiens"."""
    return name.split("|")[0].replace("_", " ")


def read_contigs(path):
    """Return the annotation rows that are contigs, each with its lineage worked out."""
    with open(path) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row.get("contig")]
    for row in rows:
        row["lineage"] = relabel_lineage(row["nearest_reference_name"], row["cluster"])
    return rows


def write_tsv(path, header, records):
    """Write a header row and its records to a tab-separated file."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def pair_distances(subset, virus_distance, host_distance):
    """Return every pair's virus, geographic and host distance, host skipped if None."""
    virus, geographic, host = [], [], []
    for i, a in enumerate(subset):
        for b in subset[i + 1:]:
            virus.append(virus_distance(a["contig"], b["contig"]))
            geographic.append(haversine_km(parse_lat_lon(a["lat_lon"]),
                                           parse_lat_lon(b["lat_lon"])))
            if host_distance:
                host.append(0.0 if a["host_species"] == b["host_species"]
                            else host_distance(a["host_species"], b["host_species"]))
    return virus, geographic, host


def permuted_distances(subset, order, virus_distance, host_distance, which):
    """Return one distance list recomputed after shuffling which contig sits at which row."""
    values = []
    for i in range(len(subset)):
        for j in range(i + 1, len(subset)):
            a, b = subset[order[i]], subset[order[j]]
            if which == "virus":
                values.append(virus_distance(a["contig"], b["contig"]))
            elif which == "geographic":
                values.append(haversine_km(parse_lat_lon(a["lat_lon"]),
                                           parse_lat_lon(b["lat_lon"])))
            else:
                values.append(0.0 if a["host_species"] == b["host_species"]
                              else host_distance(a["host_species"], b["host_species"]))
    return values


def write_matrix_overlap(rows, in_virus_tree, host_tips, outdir):
    """Write how many contigs each matrix covers, down to the set all three share."""
    in_tree = [row for row in rows if row["contig"] in in_virus_tree]
    located = [row for row in in_tree if parse_lat_lon(row["lat_lon"])]
    triple = [row for row in located if (row["host_species"] or "") in host_tips]

    no_host = sorted({row["host_species"] or "(blank)" for row in located
                      if (row["host_species"] or "") not in host_tips})

    records = [
        ["contigs in the tree set", len(rows), ""],
        ["with a virus tip", len(in_tree), "virus patristic distance"],
        ["+ with coordinates", len(located), "geographic distance"],
        ["+ with a host in the COI tree", len(triple), "host COI distance"],
        ["pairs available", len(triple) * (len(triple) - 1) // 2,
         "the partial Mantel tests run on these"],
        ["host species in the overlap", len({row["host_species"] for row in triple}), ""],
        ["distinct coordinates in the overlap", len({row["lat_lon"] for row in triple}), ""],
        ["dropped for the host matrix", len(located) - len(triple),
         "host values: " + ("; ".join(no_host) if no_host else "none")],
    ]
    write_tsv(f"{outdir}/matrix_overlap.tsv", ["measure", "value", "note"], records)
    return triple


def partial_mantel(subset, virus_distance, host_distance, control):
    """Test virus distance against one covariate holding the other, by shuffling the virus."""
    virus, geographic, host = pair_distances(subset, virus_distance, host_distance)
    tested, held = (geographic, host) if control == "host" else (host, geographic)

    r_tested = pearson(virus, tested)
    r_held = pearson(virus, held)
    r_between = pearson(tested, held)
    observed = partial_correlation(r_tested, r_held, r_between)

    # Shuffle which contig sits at which row of the virus matrix, so both covariate
    # matrices stay intact and their own correlation never changes
    random.seed(RANDOM_SEED)
    order = list(range(len(subset)))
    at_least = 0
    for _ in range(PERMUTATIONS):
        random.shuffle(order)
        shuffled = permuted_distances(subset, order, virus_distance, host_distance, "virus")
        permuted = partial_correlation(pearson(shuffled, tested), pearson(shuffled, held),
                                       r_between)
        if permuted >= observed:
            at_least += 1

    return [len(subset), len(virus), round(r_tested, 3), round(r_held, 3),
            round(r_between, 3), round(observed, 3),
            round((at_least + 1) / (PERMUTATIONS + 1), 3), PERMUTATIONS]


def write_partial_mantel(triple, virus_distance, host_distance, outdir):
    """Write the partial Mantel both ways round, on the contigs all three matrices share."""
    records = [
        ["virus vs geography, holding host COI", "host", *partial_mantel(
            triple, virus_distance, host_distance, "host")],
        ["virus vs host COI, holding geography", "geography", *partial_mantel(
            triple, virus_distance, host_distance, "geography")],
    ]
    write_tsv(f"{outdir}/partial_mantel.tsv",
              ["test", "held_constant", "n_contigs", "n_pairs", "r_virus_vs_tested",
               "r_virus_vs_held", "r_between_covariates", "partial_r", "p_value",
               "permutations"], records)


def mantel(subset, virus_distance):
    """Run a plain Mantel test of virus against geographic distance for one set of contigs."""
    virus, geographic, _ = pair_distances(subset, virus_distance, None)
    observed = pearson(geographic, virus)

    random.seed(RANDOM_SEED)
    order = list(range(len(subset)))
    at_least = 0
    for _ in range(PERMUTATIONS):
        random.shuffle(order)
        shuffled = permuted_distances(subset, order, virus_distance, None, "virus")
        if pearson(geographic, shuffled) >= observed:
            at_least += 1

    return [len(subset), len(geographic), round(observed, 3),
            round((at_least + 1) / (PERMUTATIONS + 1), 3), PERMUTATIONS]


def write_stratified_mantel(triple, located, virus_distance, outdir):
    """Write the Mantel test inside one host species at a time, and inside China."""
    by_species = defaultdict(list)
    for row in triple:
        by_species[row["host_species"]].append(row)
    ranked = sorted(by_species.items(), key=lambda item: -len(item[1]))

    records = []
    for species, subset in ranked[:STRATA_WANTED]:
        places = len({row["lat_lon"] for row in subset})
        records.append([f"within {species}", "host species", places,
                        *mantel(subset, virus_distance),
                        "yes" if places >= MIN_LOCATIONS else
                        f"no, under {MIN_LOCATIONS} locations", ""])

    # China holds almost the whole set, so this row takes contrast out rather than
    # holding anything constant, and the note has to say so wherever it is quoted
    china = [row for row in located if row["country"] == "China"]
    share = f"{len(china)}/{len(located)} of the located contigs are from China"
    records.append(["within China", "country", len({row["lat_lon"] for row in china}),
                    *mantel(china, virus_distance),
                    f"interpret with care: {share}, so this removes contrast",
                    SEEDING_NOTE])

    write_tsv(f"{outdir}/stratified_mantel.tsv",
              ["subset", "stratified_by", "n_locations", "n_contigs", "n_pairs", "mantel_r",
               "p_value", "permutations", "interpretable", "note"], records)


def write_host_by_country(rows, outdir):
    """Write the host species x country counts, the table behind the confounding figure."""
    pairs = [(row["host_species"], row["country"]) for row in rows
             if row.get("host_species") and row.get("country")]
    result = cramers_v(pairs)

    # Shuffle the country column, which breaks the link but keeps both sets of row totals
    random.seed(RANDOM_SEED)
    hosts = [host for host, _ in pairs]
    shuffled = [country for _, country in pairs]
    at_least = 0
    for _ in range(PERMUTATIONS_CRAMER):
        random.shuffle(shuffled)
        if cramers_v(list(zip(hosts, shuffled)))["V"] >= result["V"]:
            at_least += 1
    p = (at_least + 1) / (PERMUTATIONS_CRAMER + 1)

    countries = sorted({country for _, country in pairs})
    counts = defaultdict(Counter)
    for species, country in pairs:
        counts[species][country] += 1

    records = []
    for species in sorted(counts):
        row = [counts[species].get(country, 0) for country in countries]
        records.append([species, *row, sum(row), len([v for v in row if v])])
    records.append(["total", *[sum(counts[s].get(c, 0) for s in counts) for c in countries],
                    len(pairs), ""])

    write_tsv(f"{outdir}/host_by_country.tsv",
              ["host_species", *countries, "total", "n_countries"], records)

    write_tsv(f"{outdir}/host_by_country_association.tsv",
              ["variable_a", "variable_b", "n", "levels_a", "levels_b", "chi2", "df",
               "cramers_V", "p_perm", "permutations"],
              [["host_species", "country", result["n"], result["levels_a"],
                result["levels_b"], round(result["chi2"], 1), result["df"],
                round(result["V"], 3), p, PERMUTATIONS_CRAMER]])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("virus_tree")
    parser.add_argument("host_tree")
    parser.add_argument("annotation")
    parser.add_argument("outdir", nargs="?", default="results/covariates")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # Step 1: read both trees, as a lookup from tip name to node
    virus_tips = read_tree(args.virus_tree, virus_tip_name)
    host_tips = read_tree(args.host_tree, host_tip_name)
    host_tips.pop(HOST_TREE_OUTGROUP, None)

    def virus_distance(a, b):
        return newick.patristic_distance(virus_tips[a], virus_tips[b])

    def host_distance(a, b):
        return newick.patristic_distance(host_tips[a], host_tips[b])

    # Step 2: read the contigs, with the relabelled lineage each belongs to
    rows = read_contigs(args.annotation)
    print(f"{len(rows)} contigs, {len(virus_tips)} virus tips, {len(host_tips)} host tips")

    # Step 3: find the contigs all three matrices cover, which is what the partial
    # tests can use, and write that count before any test is run
    triple = write_matrix_overlap(rows, virus_tips, host_tips, args.outdir)
    print(f"all three matrices cover {len(triple)} contigs")
    if len(triple) < MIN_SUBSET:
        print("too few contigs for a partial Mantel test, stopping")
        return

    # Step 4: hold one covariate constant and test the other
    write_partial_mantel(triple, virus_distance, host_distance, args.outdir)

    # Step 5: repeat inside a single host species, where host is constant by construction
    located = [row for row in rows
               if row["contig"] in virus_tips and parse_lat_lon(row["lat_lon"])]
    write_stratified_mantel(triple, located, virus_distance, args.outdir)

    # Step 6: count how far host species and country track each other
    result = write_host_by_country(rows, args.outdir)
    print(f"host species x country: V = {result['V']:.3f} on n = {result['n']}")

    print("wrote into", args.outdir)
    for name in ["matrix_overlap", "partial_mantel", "stratified_mantel",
                 "host_by_country", "host_by_country_association"]:
        print("  ", name + ".tsv")


if __name__ == "__main__":
    main()
