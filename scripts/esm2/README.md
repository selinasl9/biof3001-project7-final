# ESM-2 scoring of E and NS5 substitutions

One runner does the whole thing on the HPC, from the repo files to the figure. Nothing
needs to be prepared first and no input files travel with it: both inputs already sit in
the final repo.

## Run it

Start it inside tmux so it keeps running after the laptop closes.

```bash
ssh selinaseptine@hpc01.sbms.hku.hk
tmux new -s esm2
cd ~/biof3001-project7-final          # wherever the final repo is cloned
conda activate /usersdata/selinaseptine/biof/env

tar -xzf ~/esm2_scoring.tar.gz -C scripts/        # puts the scripts in scripts/esm2/
bash scripts/esm2/run_esm2_scoring.sh all 16
```

Detach with ctrl-b then d, and close the laptop. Come back with
`ssh selinaseptine@hpc01.sbms.hku.hk` then `tmux attach -t esm2`.

The second argument is the thread count. Everything lands in `results/esm2/`, with a log
per stage beside the tables.

### Watching it

```bash
tail -f results/esm2/score.log                       # live, with an ETA every 50 positions
grep "positions," results/esm2/score.log | tail -1   # just the latest ETA line
grep "kept" results/esm2/regions.log                 # the coverage, should be 97 and 90
tail -5 results/esm2/test.log                        # the four test rows, at the end
```

### Checking it finished

```bash
test -f results/esm2/esm2_substitution_scores.png && echo "figure present"
grep -c "" results/esm2/substitution_scores.tsv      # 2205, the header plus 2204 rows
awk -F'\t' 'NR>1 && $10=="" {n++} END {print n+0, "unscored"}' \
    results/esm2/substitution_scores.tsv             # should be 0
cut -f11 results/esm2/substitution_scores.tsv | sort -u | tail -1   # which checkpoint ran
head -3 results/esm2/cluster_score_tests.tsv
```

The stages run in this order, and any one of them can be run on its own by name in place
of `all`:

| stage | what it does |
| --- | --- |
| `deps` | puts torch, transformers, biopython, scipy and matplotlib in the active env if they are missing |
| `refs` | fetches the 14 reference polyproteins and their E / NS5 boundaries from NCBI |
| `regions` | translates the 121 contigs and cuts E and NS5 out of them |
| `subs` | lists the substitutions of each contig against its nearest reference |
| `score` | masks each position and scores it with ESM-2, the slow stage |
| `test` | compares clusters 7 and 10 to the background and draws the figure |

### How long it takes

Timed here on four cores with the real 650M architecture: 2.0 s per E position and 4.4 s
per NS5 position, which over the 318 E and 461 NS5 positions is 45 minutes. Going from two
threads to four was very close to linear, so 16 threads on biomed1 should bring it to
roughly 15 to 20 minutes. The script prints a live ETA either way, so there is no need to
trust that estimate.

Model weights are cached in `$HF_HOME`, which defaults to `~/biof/hf_cache`, so a second
run does not download them again. If biomed1 has no outbound network, run `deps` and
`refs` on the login node first, then `score` once there too so the weights land in the
cache, and the rest will read from it.

The checkpoint is `facebook/esm2_t33_650M_UR50D`. `MODEL=facebook/esm2_t30_150M_UR50D
bash scripts/esm2/run_esm2_scoring.sh score 8` is about four times quicker at the cost of
a noisier score — if you use it, say which checkpoint the numbers came from, because it
changes how much weight they carry.

## What comes out

`results/esm2/`

| file | what it is |
| --- | --- |
| `region_coverage.tsv` | per contig and region: length, coverage of the reference peptide, internal stops, outcome |
| `region_E.faa`, `region_NS5.faa` | the extracted contig regions |
| `substitutions.tsv` | every substitution with its reference position and the residue pair |
| `substitution_scores.tsv` | the same rows plus the masked marginal score |
| `position_logprobs.tsv` | log probability of all 20 residues at every scored position |
| `contig_score_summary.tsv` | per contig: substitutions, divergence, mean and minimum score |
| `cluster_score_tests.tsv` | the Mann-Whitney and permutation tests per region and cluster |
| `flagged_substitutions.tsv` | the 25 lowest scoring substitutions in clusters 7 and 10 |
| `esm2_substitution_scores.png` / `.pdf` | the distributions and the per contig means |

## What to commit

The stage logs and the reference files are left out: the logs are a record of one run, and
the reference polyproteins, peptides and regions all come back from NCBI in seconds.

```bash
cat >> .gitignore <<'EOF'

# ESM-2 scoring: per-run logs and the NCBI references, both re-makeable
results/esm2/*.log
results/esm2/*.pdf
results/esm2/reference_polyproteins.faa
results/esm2/reference_peptides.tsv
results/esm2/reference_regions.faa
EOF

git add .gitignore scripts/esm2 results/esm2
git status --short
```

That leaves ten files under `results/esm2/`: the two region FASTAs, the coverage table,
the substitutions, the scores, the position log probabilities, the contig summary, the
cluster tests, the flagged substitutions and the figure as .png. The script still writes
the .pdf, it is just not committed.

## How the regions were found

Boundaries come from the GenBank `mat_peptide` features. Ten of the fourteen references
carry them; NC_040645.1, NC_008604.2, NC_021069.1 and NC_040682.1 do not, so their
boundaries are transferred by aligning their polyprotein to the closest annotated one.

Substitutions are called against each contig's own nearest reference rather than a
consensus, because a consensus across Quang Binh, Aedes flavivirus, Karumba and the rest
would not mean anything.

## Coverage, and what it allows

All 121 contigs translate. Requiring 80% of the reference peptide and no internal stop
codon, E is usable in 97 of 121 and NS5 in 90 of 121. Clusters 7 and 10 are both at full
coverage.

Cluster 7 is one contig (SRR29474086_363_rev, nearest Mercadeo virus) and it sits about
20% divergent in E and 11% in NS5. Cluster 10 is six contigs, all nearest Karumba virus,
all from the same SRR121132xx run series, around 7% divergent. So the comparison is n=1
and n=6-from-one-source, and the per-contig permutation test cannot reach a small p-value
for cluster 7 whatever the scores look like. The test is in the script so the limitation
shows rather than hides.

Because a more divergent contig carries more substitutions of every kind, the figure plots
mean score against substitutions per residue instead of reporting the mean on its own.

Whatever comes out, this is a model prediction. It flags positions worth looking at; it is
not evidence that any substitution changes how the protein works.
