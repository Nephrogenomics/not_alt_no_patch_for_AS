#!/bin/bash
# Whole long reads outside adaptive sampling. Run after code/run_p14.sh (needs work/p14). About 1 h on 8 cores, 16 GB RAM.
# "Usable" = rule mapq1 of as_emulate.py: primary alignment on a target gene with MAPQ >= 1.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; P="${P14:-$HERE/work/p14}"; W="$HERE/work/fulllen"; mkdir -p "$W"
grep -v patch "$P/loci.bed" > "$W/loci.bed"; grep -v control "$W/loci.bed" > "$W/loci_genes.bed"
python3 "$HERE/code/as_emulate.py" --ref primary="$P/p14_primary.fa" --ref plus_ALT="$P/p14_primary_plus_alt.fa" \
    --ref hg38.p14="$P/p14_full.fa" --source-ref "$P/p14_full.fa" --target-bed "$P/target.bed" --loci-bed "$W/loci.bed" \
    --simulate 50 --prefix-len 400,6000,15000 --error-rate 0.01 --best-n 5 --threads "${THREADS:-8}" --no-figure --out "$W/full"
python3 "$HERE/code/fulllen_alt_aware.py" --ref "$P/p14_full.fa" --primary-fai "$P/p14_primary.fa.fai" \
    --loci "$W/loci_genes.bed" --length 6000 --n 20 --out "$W/altaware_p14_6kb"
# results/fulllen_genes.tsv joins the two outputs, one row per gene.

# usable fraction at MAPQ >= 1, 5 and 20 (results/fulllen_mapq_genes.tsv)
python3 "$HERE/code/fulllen_mapq.py"
