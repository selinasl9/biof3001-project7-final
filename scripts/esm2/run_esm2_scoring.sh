#!/usr/bin/env bash
#
# run_esm2_scoring.sh
#
# Score the E and NS5 substitutions with ESM-2, from the repo files to the figure.
#
# Everything downloads itself: the reference records from NCBI, the model weights from
# HuggingFace on the first scoring run. Run the whole thing from the repo root.
#
# Inputs:
#   STAGE      which stage to run, default all, see below
#   THREADS    CPU threads for the model, default 8
#
# Outputs:
#   results/esm2/        every table, the figure + a log per stage
#   $HF_HOME             the model weights, kept so a rerun does not download again
#
# Stages, in the order they run:
#   deps      put torch and transformers in the active env, if they are not there
#   refs      fetch the reference polyproteins + their E / NS5 boundaries from NCBI
#   regions   translate the 121 contigs and cut E and NS5 out of them
#   subs      list the substitutions of each contig against its nearest reference
#   score     mask each position and score it, this is the slow stage
#   test      compare the divergent clusters to the background + draw the figure
#   all       every stage above, in order
#
set -euo pipefail

# Set the paths, the model + the clusters the test asks about
SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${OUT:-results/esm2}"
CONTIGS="${CONTIGS:-results/msa/complete/allmembers_c0-27.fa}"
ANNOTATION="${ANNOTATION:-results/msa/complete/tree_gt08/contig_annotation.tsv}"
MODEL="${MODEL:-facebook/esm2_t33_650M_UR50D}"
CLUSTERS="${CLUSTERS:-7 10}"
export HF_HOME="${HF_HOME:-$HOME/biof/hf_cache}"

STAGE="${1:-all}"
THREADS="${2:-8}"

# Stop with a clear message rather than halfway through a stage
need_file() {
    [ -f "$1" ] || { echo "$1 not found, run this from the repo root" >&2; exit 1; }
}

# Run a stage, keeping its terminal output in a log as well
logged() {
    local name="$1"; shift
    echo "== $name"
    "$@" 2>&1 | tee "$OUT/${name}.log"
}

mkdir -p "$OUT"

if [ "$STAGE" = "deps" ] || [ "$STAGE" = "all" ]; then
    echo "== deps"
    # The plain PyPI wheel pulls the CUDA build, which works on CPU but is a large download,
    # so take the CPU wheel where that index is reachable
    python3 -m pip install --quiet --upgrade biopython scipy matplotlib
    python3 -c "import torch" 2>/dev/null \
        || python3 -m pip install --quiet torch --index-url https://download.pytorch.org/whl/cpu \
        || python3 -m pip install --quiet torch
    python3 -c "import transformers" 2>/dev/null || python3 -m pip install --quiet transformers
    python3 -c "import torch, transformers; print('torch', torch.__version__, '/ transformers', transformers.__version__)"
fi

if [ "$STAGE" = "refs" ] || [ "$STAGE" = "all" ]; then
    need_file "$ANNOTATION"
    logged refs python3 -u "$SCRIPTS/fetch_reference_peptides.py" \
        --annotation "$ANNOTATION" \
        --out-faa "$OUT/reference_polyproteins.faa" \
        --out-peptides "$OUT/reference_peptides.tsv"
fi

if [ "$STAGE" = "regions" ] || [ "$STAGE" = "all" ]; then
    need_file "$CONTIGS"
    logged regions python3 -u "$SCRIPTS/extract_e_ns5_regions.py" \
        --contigs "$CONTIGS" \
        --annotation "$ANNOTATION" \
        --references "$OUT/reference_polyproteins.faa" \
        --peptides "$OUT/reference_peptides.tsv" \
        --out-prefix "$OUT/"
fi

if [ "$STAGE" = "subs" ] || [ "$STAGE" = "all" ]; then
    logged subs python3 -u "$SCRIPTS/build_substitution_table.py" \
        --regions "E=$OUT/region_E.faa" "NS5=$OUT/region_NS5.faa" \
        --references "$OUT/reference_polyproteins.faa" \
        --peptides "$OUT/reference_peptides.tsv" \
        --coverage "$OUT/region_coverage.tsv" \
        --out-templates "$OUT/reference_regions.faa" \
        --out-substitutions "$OUT/substitutions.tsv"
fi

if [ "$STAGE" = "score" ] || [ "$STAGE" = "all" ]; then
    echo "model $MODEL, weights cached in $HF_HOME"
    logged score python3 -u "$SCRIPTS/score_substitutions_esm2.py" \
        --templates "$OUT/reference_regions.faa" \
        --substitutions "$OUT/substitutions.tsv" \
        --out-scores "$OUT/substitution_scores.tsv" \
        --out-logprobs "$OUT/position_logprobs.tsv" \
        --model "$MODEL" \
        --threads "$THREADS"
fi

if [ "$STAGE" = "test" ] || [ "$STAGE" = "all" ]; then
    logged test python3 -u "$SCRIPTS/test_divergent_clusters.py" \
        --scores "$OUT/substitution_scores.tsv" \
        --coverage "$OUT/region_coverage.tsv" \
        --clusters $CLUSTERS \
        --out-prefix "$OUT/"
fi

echo "done, everything is in $OUT"
