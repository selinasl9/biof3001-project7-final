#!/usr/bin/env python3
"""
make_country_sampling_table.py

Write Table 1, the table that opens the results: what was screened in each country and
what came out of it.

Inputs:
    SCREENED      bioprojects_screened.tsv, the BioProjects kept after screening
    ANNOTATION    contig_annotation.tsv, one row per genome in the tree set

Outputs, both into OUTDIR:
    country_sampling.tsv            one row per country, screened and recovered side by side
    country_sampling_footnotes.tsv  the counting rules the table needs to be read with

A BioProject listing two countries is counted under each of them, so the runs column
sums to more than the number of runs screened; the footnotes file says by how much.
"""

import argparse
import csv
import os
from collections import Counter, defaultdict

# Set which BioProjects count as screened + how the country field is split
# bioprojects_screened.tsv holds every BioProject looked at, keep says which were taken on
KEEP_COLUMN = "keep"
KEEP_VALUE = "yes"
COUNTRY_SEPARATOR = ";"

GENUS_ONLY_SUFFIX = " (genus only)"
NO_HOST_LABEL = "not identified"


def read_screened(path):
    """Return the kept BioProjects as (bioproject, countries, n_runs) triples."""
    with open(path) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")
                if row.get(KEEP_COLUMN) == KEEP_VALUE]
    return [(row["bioproject"],
             [name.strip() for name in row["countries"].split(COUNTRY_SEPARATOR)],
             int(row["n_runs"])) for row in rows]


def read_contigs(path):
    """Return the annotation rows that are contigs."""
    with open(path) as handle:
        return [row for row in csv.DictReader(handle, delimiter="\t") if row.get("contig")]


def host_label(row):
    """Return the host name for the table, marking a row identified only to genus."""
    species = (row.get("host_species") or "").strip()
    if not species:
        return NO_HOST_LABEL
    if len(species.split()) == 1:
        return species + GENUS_ONLY_SUFFIX
    return species


def years(rows):
    """Return the collection years present, as a range or a list, blank if none are given."""
    found = sorted({row["collection_date"][:4] for row in rows
                    if (row.get("collection_date") or "").strip()})
    if not found:
        return ""
    if len(found) == 1:
        return found[0]
    span = [str(year) for year in range(int(found[0]), int(found[-1]) + 1)]
    return f"{found[0]}-{found[-1]}" if found == span else ", ".join(found)


def write_tsv(path, header, records):
    """Write a header row and its records to a tab-separated file."""
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("screened")
    parser.add_argument("annotation")
    parser.add_argument("outdir", nargs="?", default="results/tables")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # Step 1: add up what was screened per country, counting a two-country BioProject
    # under both, which is the only split its metadata allows
    screened = read_screened(args.screened)
    projects_screened = defaultdict(set)
    runs_screened = Counter()
    for bioproject, countries, n_runs in screened:
        for country in countries:
            projects_screened[country].add(bioproject)
            runs_screened[country] += n_runs

    # Step 2: group the genomes by the country they came from
    contigs = read_contigs(args.annotation)
    by_country = defaultdict(list)
    for row in contigs:
        by_country[row["country"]].append(row)

    # Step 3: write one row per country screened, genomes first so the table opens on
    # the countries that gave a result
    records = []
    for country in sorted(projects_screened,
                          key=lambda name: (-len(by_country.get(name, [])), name)):
        rows = by_country.get(country, [])
        hosts = sorted({host_label(row) for row in rows})
        records.append([
            country,
            len(projects_screened[country]),
            runs_screened[country],
            len({row["run"] for row in rows}),
            len(rows),
            len({row["cluster"] for row in rows}),
            len([host for host in hosts if host != NO_HOST_LABEL]),
            "; ".join(hosts),
            years(rows),
        ])

    header = ["Country", "BioProjects", "Runs screened", "Runs with a genome", "Genomes",
              "Clusters", "Host taxa (n)", "Host taxa of the genomes", "Collection years"]
    records.append(["Total", len({b for b, _, _ in screened}),
                    sum(n for _, _, n in screened),
                    len({row["run"] for row in contigs}), len(contigs),
                    len({row["cluster"] for row in contigs}),
                    len({host_label(row) for row in contigs} - {NO_HOST_LABEL}), "",
                    years(contigs)])
    write_tsv(f"{args.outdir}/country_sampling.tsv", header, records)

    # Step 4: write the counting rules, since the runs column does not add up without them
    shared = [(bioproject, countries) for bioproject, countries, _ in screened
              if len(countries) > 1]
    double_counted = sum(n for _, countries, n in screened if len(countries) > 1)
    write_tsv(f"{args.outdir}/country_sampling_footnotes.tsv", ["note", "detail"], [
        ["Runs screened", "runs in the BioProjects taken on after screening, not runs "
                          "that produced a contig"],
        ["Genomes", "contigs in the tree set, one row each"],
        ["Clusters", "CD-HIT clusters the country's genomes fall in"],
        ["Host taxa", f"the hosts of the genomes recovered, not of everything screened, so "
                      f"a country with no genomes is blank here and in the years column; "
                      f"host names given to species or genus; {NO_HOST_LABEL} is not "
                      f"counted, and {GENUS_ONLY_SUFFIX.strip()} marks a host with no "
                      f"species in its BioSample"],
        ["Two-country BioProjects",
         "; ".join(f"{bioproject} ({', '.join(countries)})" for bioproject, countries
                   in shared) or "none"],
        ["Double counted runs", f"{double_counted} runs are counted under two countries, "
                                f"so the column sums above the total"],
    ])

    print("wrote into", args.outdir)
    for name in ["country_sampling", "country_sampling_footnotes"]:
        print("  ", name + ".tsv")


if __name__ == "__main__":
    main()
