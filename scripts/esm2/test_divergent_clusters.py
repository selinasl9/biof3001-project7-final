#!/usr/bin/env python3
"""
test_divergent_clusters.py

Ask whether the substitutions of the divergent clusters score lower than all the rest.

The background is every scored substitution in the set. A cluster is compared to it twice,
by substitution with a Mann-Whitney test and by contig with a permutation test on the mean,
as substitutions within one contig are not independent of each other. Divergence from the
reference is reported beside both, as a contig far from its reference carries more
substitutions of every kind and would score low for that reason alone.

Inputs:
    --scores    substitution_scores.tsv from score_substitutions_esm2.py
    --coverage  region_coverage.tsv from extract_e_ns5_regions.py, for the region lengths
    --clusters  the clusters to test against the background, default 7 and 10

Outputs:
    cluster_score_tests.tsv    a row per region and cluster tested
    contig_score_summary.tsv   per contig, its substitutions, divergence + mean score
    flagged_substitutions.tsv  the lowest scoring substitutions of those clusters
    esm2_substitution_scores.png / .pdf   the distributions + the per contig means

All four are written under --out-prefix.
"""

import argparse
import csv
import statistics
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# Set the figure colours, the permutation count + how many substitutions to flag
BACKGROUND_COLOUR = "#BBBBBB"
FOCUS_COLOURS = {"7": "#CC3311", "10": "#0077BB"}
PERMUTATIONS = 10000
TOP_FLAGGED = 25


def read_tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def permutation_p(focus, others, rng):
    """Return the one-sided permutation p for the focus contigs scoring lower."""
    pool = np.array(focus + others, dtype=float)
    observed = np.mean(focus)
    n = len(focus)
    count = 0
    for _ in range(PERMUTATIONS):
        rng.shuffle(pool)
        if np.mean(pool[:n]) <= observed:
            count += 1
    return (count + 1) / (PERMUTATIONS + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True)
    parser.add_argument("--coverage", required=True)
    parser.add_argument("--clusters", nargs="+", default=["7", "10"])
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    scores = [r for r in read_tsv(args.scores) if r["masked_marginal"] != ""]
    for row in scores:
        row["score"] = float(row["masked_marginal"])

    region_aa = {}
    for row in read_tsv(args.coverage):
        if row["outcome"] == "kept":
            region_aa[(row["contig"], row["region"])] = int(row["region_aa"])

    regions = sorted({r["region"] for r in scores})
    rng = np.random.default_rng(args.seed)

    # Step 1: summarise each contig and region
    by_contig = defaultdict(list)
    for row in scores:
        by_contig[(row["contig"], row["region"])].append(row)

    contig_rows = []
    for (contig, region), rows in sorted(by_contig.items()):
        length = region_aa.get((contig, region))
        values = [r["score"] for r in rows]
        contig_rows.append({
            "contig": contig,
            "cluster": rows[0]["cluster"],
            "region": region,
            "reference": rows[0]["reference"],
            "region_aa": length or "",
            "substitutions": len(rows),
            "divergence": round(len(rows) / length, 4) if length else "",
            "mean_score": round(statistics.fmean(values), 4),
            "min_score": round(min(values), 4),
        })

    with open(args.out_prefix + "contig_score_summary.tsv", "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(contig_rows[0]),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(contig_rows)

    # Step 2: test each cluster of interest against the background
    tests = []
    for region in regions:
        region_scores = [r for r in scores if r["region"] == region]
        region_contigs = [r for r in contig_rows if r["region"] == region]
        for cluster in args.clusters:
            focus_subs = [r["score"] for r in region_scores if r["cluster"] == cluster]
            other_subs = [r["score"] for r in region_scores if r["cluster"] != cluster]
            focus_means = [r["mean_score"] for r in region_contigs if r["cluster"] == cluster]
            other_means = [r["mean_score"] for r in region_contigs if r["cluster"] != cluster]
            if not focus_subs or not other_subs:
                continue

            mw = stats.mannwhitneyu(focus_subs, other_subs, alternative="less")
            perm_p = (permutation_p(focus_means, other_means, rng)
                      if focus_means and other_means else "")
            tests.append({
                "region": region,
                "cluster": cluster,
                "contigs": len(focus_means),
                "substitutions": len(focus_subs),
                "mean_score": round(statistics.fmean(focus_subs), 4),
                "background_mean_score": round(statistics.fmean(other_subs), 4),
                "mannwhitney_u": round(float(mw.statistic), 1),
                "mannwhitney_p": "%.4g" % mw.pvalue,
                "contig_permutation_p": ("%.4g" % perm_p) if perm_p != "" else "",
                "mean_divergence": round(statistics.fmean(
                    [r["divergence"] for r in region_contigs
                     if r["cluster"] == cluster and r["divergence"] != ""]), 4),
            })

    with open(args.out_prefix + "cluster_score_tests.tsv", "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(tests[0]),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(tests)

    # Step 3: list the lowest scoring substitutions in the clusters of interest
    flagged = sorted((r for r in scores if r["cluster"] in args.clusters),
                     key=lambda r: r["score"])[:TOP_FLAGGED]
    with open(args.out_prefix + "flagged_substitutions.tsv", "w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["contig", "cluster", "region", "reference", "ref_position",
                         "ref_aa", "contig_aa", "masked_marginal"])
        for row in flagged:
            writer.writerow([row["contig"], row["cluster"], row["region"], row["reference"],
                             row["ref_position"], row["ref_aa"], row["contig_aa"],
                             "%.3f" % row["score"]])

    # Step 4: draw the background distribution and the divergence comparison
    fig, axes = plt.subplots(2, len(regions), figsize=(5.2 * len(regions), 7.4))
    axes = np.atleast_2d(axes)
    for column, region in enumerate(regions):
        region_scores = [r for r in scores if r["region"] == region]
        region_contigs = [r for r in contig_rows if r["region"] == region]

        top = axes[0, column]
        background = [r["score"] for r in region_scores if r["cluster"] not in args.clusters]
        bins = np.linspace(min(r["score"] for r in region_scores),
                           max(r["score"] for r in region_scores), 45)
        top.hist(background, bins=bins, color=BACKGROUND_COLOUR, density=True,
                 label="all other clusters (n=%d)" % len(background))
        for cluster in args.clusters:
            values = [r["score"] for r in region_scores if r["cluster"] == cluster]
            if not values:
                continue
            top.hist(values, bins=bins, histtype="step", linewidth=1.8, density=True,
                     color=FOCUS_COLOURS.get(cluster, "#000000"),
                     label="cluster %s (n=%d)" % (cluster, len(values)))
        top.set_title("%s substitutions" % region)
        top.set_xlabel("ESM-2 masked marginal, log p(contig) - log p(reference)")
        top.set_ylabel("density")
        top.legend(fontsize=7, frameon=False)

        bottom = axes[1, column]
        for row in region_contigs:
            if row["divergence"] == "":
                continue
            focus = row["cluster"] in args.clusters
            bottom.scatter(row["divergence"], row["mean_score"],
                           s=46 if focus else 20,
                           color=FOCUS_COLOURS.get(row["cluster"], BACKGROUND_COLOUR),
                           edgecolor="#444444" if focus else "none",
                           linewidth=0.6, zorder=3 if focus else 2)
        bottom.set_xlabel("substitutions per aligned residue")
        bottom.set_ylabel("mean masked marginal per contig")
        bottom.set_title("%s, per contig" % region)
        for cluster in args.clusters:
            bottom.scatter([], [], color=FOCUS_COLOURS.get(cluster, "#000000"),
                           label="cluster %s" % cluster)
        bottom.scatter([], [], color=BACKGROUND_COLOUR, label="other clusters")
        bottom.legend(fontsize=7, frameon=False)

    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(args.out_prefix + "esm2_substitution_scores.png", dpi=300)
    fig.savefig(args.out_prefix + "esm2_substitution_scores.pdf")

    for row in tests:
        print(row)


if __name__ == "__main__":
    main()
