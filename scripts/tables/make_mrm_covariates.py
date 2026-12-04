#!/usr/bin/env python3
"""
make_mrm_covariates.py

Regress virus distance on every covariate at once, which the partial Mantel tests cannot
do because they hold only one thing constant at a time.

Inputs:
    VIRUS_TREE    the .treefile the figures are drawn from
    HOST_TREE     the host COI .treefile, tip names like Culex_pipiens|KX...
    ANNOTATION    contig_annotation.tsv

Outputs, both into OUTDIR:
    mrm_covariates.tsv              a coefficient per covariate, with a permutation p value
    mrm_predictor_correlations.tsv  how far the covariates track each other

The model is a multiple regression on distance matrices: one row per pair of contigs,
virus patristic distance against geographic distance, host COI distance, time apart and
whether the pair came from different BioProjects. Coefficients are standardised, so they
can be read against each other. Significance comes from shuffling which contig sits at
which row of the virus matrix, which keeps every covariate matrix intact.
"""

import argparse
import csv
import math
import os
import random
import sys
from collections import Counter

sys.path.insert(0, __file__.rsplit("/", 2)[0])
from common import newick
from common.geography import parse_lat_lon

# Set the test settings + the covariates, in the order the output table lists them
# Each run reseeds, so a p value does not depend on anything that ran before it
PERMUTATIONS = 999
RANDOM_SEED = 1

PREDICTORS = ["geography_km", "host_coi", "time_years", "different_bioproject"]

EARTH_RADIUS_KM = 6371.0

# The outgroup sits inside the Culex group on a single COI gene, so it is no use as a host
HOST_TREE_OUTGROUP = "Drosophila melanogaster"

# A date given as a year alone is placed mid-year, so it is not treated as 1 January
MID_YEAR = 0.5
DAYS_IN_YEAR = 365.0


def haversine_km(a, b):
    """Return the great-circle distance in km between two (latitude, longitude) pairs."""
    lat1, lon1 = map(math.radians, a)
    lat2, lon2 = map(math.radians, b)
    h = (math.sin((lat2 - lat1) / 2) ** 2
         + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2)
    return 2 * EARTH_RADIUS_KM * math.asin(math.sqrt(h))


def fractional_year(text):
    """Turn a collection date into a year as a decimal, or None if there is no year in it."""
    parts = (text or "").strip().split("-")
    if not parts or not parts[0].isdigit() or len(parts[0]) != 4:
        return None
    year = int(parts[0])
    if len(parts) == 1:
        return year + MID_YEAR
    month = int(parts[1]) if parts[1].isdigit() else 1
    day = int(parts[2]) if len(parts) > 2 and parts[2].isdigit() else 1
    return year + ((month - 1) * 30.4 + day - 1) / DAYS_IN_YEAR


def pearson(x, y):
    """Return the Pearson correlation of two equal-length lists, 0 if either is flat."""
    n = len(x)
    mean_x, mean_y = sum(x) / n, sum(y) / n
    sd_x = math.sqrt(sum((a - mean_x) ** 2 for a in x))
    sd_y = math.sqrt(sum((b - mean_y) ** 2 for b in y))
    if not sd_x or not sd_y:
        return 0.0
    return sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y)) / (sd_x * sd_y)


def standardise(values):
    """Return a list rescaled to mean 0 and standard deviation 1, unchanged if it is flat."""
    n = len(values)
    mean = sum(values) / n
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / n)
    if not sd:
        return [0.0] * n
    return [(v - mean) / sd for v in values]


def invert(matrix):
    """Return the inverse of a small square matrix by Gauss-Jordan elimination."""
    size = len(matrix)
    work = [list(row) + [1.0 if i == j else 0.0 for j in range(size)]
            for i, row in enumerate(matrix)]

    for column in range(size):
        pivot = max(range(column, size), key=lambda r: abs(work[r][column]))
        if abs(work[pivot][column]) < 1e-12:
            raise ValueError("the covariates are collinear, so the model cannot be fitted")
        work[column], work[pivot] = work[pivot], work[column]

        divisor = work[column][column]
        work[column] = [v / divisor for v in work[column]]
        for row in range(size):
            if row != column and work[row][column]:
                factor = work[row][column]
                work[row] = [v - factor * w for v, w in zip(work[row], work[column])]

    return [row[size:] for row in work]


def multiply(matrix, vector):
    """Return the product of a matrix and a vector."""
    return [sum(value * v for value, v in zip(row, vector)) for row in matrix]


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
    """Return the annotation rows that are contigs."""
    with open(path) as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row.get("contig")]


def write_tsv(path, header, records):
    """Write a header row and its records to a tab-separated file."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def usable_contigs(rows, virus_tips, host_tips):
    """Return the contigs that carry every matrix the model needs, date included."""
    usable = []
    for row in rows:
        if (row["contig"] in virus_tips and parse_lat_lon(row["lat_lon"])
                and (row["host_species"] or "") in host_tips
                and fractional_year(row["collection_date"]) is not None):
            usable.append(row)
    return usable


def build_columns(subset, host_distance):
    """Return the covariate columns, one value per pair, in PREDICTORS order."""
    columns = {name: [] for name in PREDICTORS}
    for i, a in enumerate(subset):
        for b in subset[i + 1:]:
            columns["geography_km"].append(
                haversine_km(parse_lat_lon(a["lat_lon"]), parse_lat_lon(b["lat_lon"])))
            columns["host_coi"].append(
                0.0 if a["host_species"] == b["host_species"]
                else host_distance(a["host_species"], b["host_species"]))
            columns["time_years"].append(
                abs(fractional_year(a["collection_date"])
                    - fractional_year(b["collection_date"])))
            columns["different_bioproject"].append(
                0.0 if a["bioproject"] == b["bioproject"] else 1.0)
    return columns


def virus_column(subset, order, virus_distance):
    """Return the virus distance of every pair, after shuffling which contig sits where."""
    return [virus_distance(subset[order[i]]["contig"], subset[order[j]]["contig"])
            for i in range(len(subset)) for j in range(i + 1, len(subset))]


def fit(inverse, design, response):
    """Return the regression coefficients and R squared, for a design already inverted."""
    moment = [sum(column[row] * response[row] for row in range(len(response)))
              for column in design]
    coefficients = multiply(inverse, moment)

    mean = sum(response) / len(response)
    total = sum((value - mean) ** 2 for value in response)
    residual = sum((value - sum(c * column[row] for c, column in zip(coefficients, design)))
                   ** 2 for row, value in enumerate(response))
    return coefficients, 1 - residual / total if total else 0.0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("virus_tree")
    parser.add_argument("host_tree")
    parser.add_argument("annotation")
    parser.add_argument("outdir", nargs="?", default="results/covariates")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    random.seed(RANDOM_SEED)

    # Step 1: read both trees, as a lookup from tip name to node
    virus_tips = read_tree(args.virus_tree, virus_tip_name)
    host_tips = read_tree(args.host_tree, host_tip_name)
    host_tips.pop(HOST_TREE_OUTGROUP, None)

    def virus_distance(a, b):
        return newick.patristic_distance(virus_tips[a], virus_tips[b])

    def host_distance(a, b):
        return newick.patristic_distance(host_tips[a], host_tips[b])

    # Step 2: keep the contigs that carry every matrix the model needs
    rows = read_contigs(args.annotation)
    subset = usable_contigs(rows, virus_tips, host_tips)
    pairs = len(subset) * (len(subset) - 1) // 2
    print(f"{len(subset)} contigs of {len(rows)}, {pairs} pairs, "
          f"{len(set(row['bioproject'] for row in subset))} BioProjects")

    # Step 3: build the covariate columns and standardise them, so one coefficient can be
    # read against another whatever units it came in
    columns = build_columns(subset, host_distance)
    design = [standardise(columns[name]) for name in PREDICTORS]
    design.append([1.0] * pairs)

    # Step 4: invert the design once, since only the response changes under permutation
    moments = [[sum(a * b for a, b in zip(first, second)) for second in design]
               for first in design]
    inverse = invert(moments)

    observed_response = standardise(virus_column(subset, list(range(len(subset))),
                                                 virus_distance))
    coefficients, r_squared = fit(inverse, design, observed_response)

    # Step 5: shuffle which contig sits at which row of the virus matrix, which leaves
    # every covariate matrix and their correlations untouched
    order = list(range(len(subset)))
    beaten = [0] * len(PREDICTORS)
    beaten_model = 0
    for _ in range(PERMUTATIONS):
        random.shuffle(order)
        permuted = standardise(virus_column(subset, order, virus_distance))
        shuffled_coefficients, shuffled_r2 = fit(inverse, design, permuted)
        for index in range(len(PREDICTORS)):
            if abs(shuffled_coefficients[index]) >= abs(coefficients[index]):
                beaten[index] += 1
        if shuffled_r2 >= r_squared:
            beaten_model += 1

    # Step 6: write a row per covariate, then the model as a whole
    records = []
    for index, name in enumerate(PREDICTORS):
        records.append([name, round(coefficients[index], 4),
                        round(pearson(columns[name], observed_response), 3),
                        round((beaten[index] + 1) / (PERMUTATIONS + 1), 3)])
    records.append(["model R2", round(r_squared, 4), "",
                    round((beaten_model + 1) / (PERMUTATIONS + 1), 3)])

    write_tsv(f"{args.outdir}/mrm_covariates.tsv",
              ["term", "standardised_coefficient", "simple_r_with_virus", "p_value"],
              records)

    # Step 7: write how far the covariates track each other, since a coefficient means
    # little when two predictors carry the same information
    correlations = [[name] + [round(pearson(columns[name], columns[other]), 3)
                              for other in PREDICTORS] for name in PREDICTORS]
    write_tsv(f"{args.outdir}/mrm_predictor_correlations.tsv",
              ["predictor", *PREDICTORS], correlations)

    print(f"model R2 = {r_squared:.4f} over {PERMUTATIONS} permutations")
    for index, name in enumerate(PREDICTORS):
        print(f"  {name:22s} b = {coefficients[index]:+.4f}  "
              f"p = {(beaten[index] + 1) / (PERMUTATIONS + 1):.3f}")
    print("wrote into", args.outdir)


if __name__ == "__main__":
    main()
