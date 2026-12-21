#!/bin/bash
# hg38.p14 emulation with the short-read preset of minimap2 (sr), on 400 and 450 bases (Additional file 10).
# The adaptive-sampling guide of Oxford Nanopore states that the decision aligner uses this preset with modified
# parameters, which are not public; this run uses the standard preset. Run code/run_p14.sh first: it writes the
# reduced references, the target BED and the loci to work/p14. About 4 h and more than 30 GB of memory: use a cluster.
# Usage: bash code/run_p14_sr.sh      -> results/emu_p14_sr_summary.tsv
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="${WORK:-$HERE/work/p14}"; THREADS="${THREADS:-8}"; N="${N:-1000}"; SEED="${SEED:-20261219}"
python3 "$HERE/code/as_emulate.py" \
    --ref primary="$WORK/p14_primary.fa" --ref plus_ALT="$WORK/p14_primary_plus_alt.fa" \
    --ref plus_fix="$WORK/p14_primary_plus_fix.fa" --ref plus_novel="$WORK/p14_primary_plus_novel.fa" \
    --ref hg38.p14="$WORK/p14_full.fa" \
    --source-ref "$WORK/p14_full.fa" --target-bed "$WORK/target.bed" --loci-bed "$WORK/loci.bed" \
    --simulate "$N" --seed "$SEED" --preset sr --prefix-len 400,450 --best-n 5 --threads "$THREADS" --no-figure \
    --out "$HERE/results/emu_p14_sr"
# then, with Additional file 6 of the article (clinical_genes.py --af6):
#   python3 code/p14_sr_compare.py <Additional_file_6_hg38p14_gene_keep.tsv> results/emu_p14_sr_summary.tsv results/p14_sr_gene_keep.tsv
