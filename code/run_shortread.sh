#!/bin/bash
# Short paired reads (2 x 150 and 2 x 100 b) outside adaptive sampling. Run after code/run_fulllen.sh (needs work/p14 and
# work/fulllen/loci_genes.bed). Needs minimap2, samtools and bwa 0.7.19 on PATH. The three bwa indexes take about 1 h each, 6 GB RAM.
# "Usable" = primary alignment on the gene (right chromosome, within 1 kb) with MAPQ >= 1.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; P="${P14:-$HERE/work/p14}"; W="$HERE/work/fulllen"; B="$HERE/work/bwa"
T="${THREADS:-8}"; mkdir -p "$B"
for f in p14_full p14_primary p14_primary_plus_alt; do
    ln -sf "$P/$f.fa" "$B/$f.fa"; ln -sf "$P/$f.fa.fai" "$B/$f.fa.fai"
    [ -s "$P/$f.fa.fai" ] || samtools faidx "$P/$f.fa"
    [ -s "$B/$f.fa.sa" ] || bwa index -a bwtsw "$B/$f.fa" > "$B/index_$f.log" 2>&1
done
C=(--source "$P/p14_primary.fa" --primary-fai "$P/p14_primary.fa.fai" --loci "$W/loci_genes.bed" --n 100 --threads "$T")
for L in 150 100; do
    # minimap2 -ax sr, with and without --alt (all non-primary contigs)
    python3 "$HERE/code/shortread_compare.py" --ref primary="$P/p14_primary.fa" --ref plus_ALT="$P/p14_primary_plus_alt.fa" \
        --ref p14="$P/p14_full.fa" --ref p14_altaware="$P/p14_full.fa,alt" --length $L "${C[@]}" --out "$W/sr$L"
    # bwa mem: .alt ignored (-j), ALT-aware with all non-primary contigs, ALT-aware with the 261 GRCh38 ALT contigs only
    python3 "$HERE/code/shortread_compare.py" --ref bwa_p14="bwa:$B/p14_full.fa" --ref bwa_p14_altaware="bwa:$B/p14_full.fa,alt" \
        --ref bwa_p14_alt261only="bwa:$B/p14_full.fa,alt=$P/orig_alt.txt" --length $L "${C[@]}" --out "$W/bwa${L}_p14"
    # the common short-read setting: ALT contigs, no patch, with and without the standard list of the 261 ALT contigs
    python3 "$HERE/code/shortread_compare.py" --ref bwa_plusALT="bwa:$B/p14_primary_plus_alt.fa" \
        --ref bwa_plusALT_alt261="bwa:$B/p14_primary_plus_alt.fa,alt=$P/orig_alt.txt" --length $L "${C[@]}" --out "$W/bwa${L}_plusALT"
done
python3 "$HERE/code/shortread_compare.py" --ref bwa_primary="bwa:$B/p14_primary.fa" --length 150 "${C[@]}" --out "$W/bwa150_primary"
# results/shortread_genes.tsv joins the outputs, one row per gene:
python3 - "$W" "$HERE/results/shortread_genes.tsv" <<'PY'
import csv, sys
w, out = sys.argv[1:]; cols = {}; rows = None
for L in ("150", "100"):
    for f in (f"sr{L}", f"bwa{L}_p14", f"bwa{L}_plusALT") + (("bwa150_primary",) if L == "150" else ()):
        R = list(csv.DictReader(open(f"{w}/{f}.tsv"), delimiter="\t")); rows = rows or [r["locus"] for r in R]
        for c in R[0]:
            if c != "locus": cols[f"{'mm2_' if f.startswith('sr') else ''}{c}_{L}"] = {r["locus"]: r[c] for r in R}
with open(out, "w") as o:
    o.write("gene\tclass\t" + "\t".join(cols) + "\n")
    for k in rows: o.write("\t".join(k.split("|")[:2]) + "\t" + "\t".join(cols[c][k] for c in cols) + "\n")
PY
