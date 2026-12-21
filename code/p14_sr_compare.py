#!/usr/bin/env python3
"""Additional file 10: hg38.p14 emulation with the short-read preset of minimap2, gene by gene, beside the map-ont run.

Usage: p14_sr_compare.py Additional_file_6_hg38p14_gene_keep.tsv results/emu_p14_sr_summary.tsv OUT.tsv
Additional file 6 of the article (written by clinical_genes.py --af6) gives the map-ont keep-rate and the GenCC and ACMG status.
Reads simulated from the primary haplotype, primary-hit rule (readfish rule against hg38.p14 in the last columns).
Prints the gene counts quoted in the article."""
import csv, sys
keep, summ, out = sys.argv[1:4]
REFS = ["primary", "plus_ALT", "plus_fix", "plus_novel", "hg38.p14"]; PL = ["400", "450"]
base = [r for r in csv.DictReader(open(keep), delimiter="\t") if r["counterpart_class"] != "control"]
cl = {r["gene"]: (r["gencc_best_classification"], r["acmg_sf_v3.3"]) for r in base}
K = {}; RF = {}
for r in csv.DictReader(open(summ), delimiter="\t"):
    g, c, hap = r["locus"].split("|")
    if hap != "primary" or c == "control": continue
    if r["rule"] == "primary": K[(g, r["prefix_len"], r["ref"])] = float(r["keep_rate"])
    if r["rule"] == "readfish" and r["ref"] == "hg38.p14": RF[(g, r["prefix_len"])] = float(r["keep_rate"])
rows = []
for r in base:
    g = r["gene"]; gc, ac = cl[g]
    rows.append([g, r["counterpart_class"], float(r["keep_primaryhit_hg38.p14"])] + [K[(g, p, f)] for p in PL for f in REFS] + [RF[(g, p)] for p in PL] + [gc, ac])
with open(out, "w") as o:
    o.write("\t".join(["gene", "counterpart_class", "keep_mapont_400_hg38.p14"] + [f"keep_sr_{p}_{f}" for p in PL for f in REFS]
                      + [f"keep_readfish_sr_{p}_hg38.p14" for p in PL] + ["gencc_best_classification", "acmg_sf_v3.3"]) + "\n")
    for x in rows: o.write("\t".join(f"{v:.3f}" if isinstance(v, float) else v for v in x) + "\n")
dis = [x[-2] in ("Definitive", "Strong", "Moderate") for x in rows]
def count(col, thr): return sum(x[col] < thr for x in rows), sum(x[col] < thr and d for x, d in zip(rows, dis))
print(f"{len(rows)} genes, {sum(dis)} disease genes")
for name, col in (("map-ont 400", 2), ("sr 400", 7), ("sr 450", 12)):
    a, b = count(col, 0.8), count(col, 0.55)
    print(f"  {name:12s} below 0.8: {a[0]} genes, {a[1]} disease genes | below 0.55: {b[0]}, {b[1]} | ACMG below 0.8: {sum(x[col] < 0.8 and x[-1] == 'yes' for x in rows)}")
x0 = [x[2] for x in rows]
for name, col in (("sr 400", 7), ("sr 450", 12)):
    y = [x[col] for x in rows]; n = len(y); mx, my = sum(x0) / n, sum(y) / n
    r_ = sum((a - mx) * (b - my) for a, b in zip(x0, y)) / (sum((a - mx) ** 2 for a in x0) * sum((b - my) ** 2 for b in y)) ** 0.5
    d = sorted(abs(a - b) for a, b in zip(x0, y)); flip = [(a < 0.8) != (b < 0.8) for a, b in zip(x0, y)]
    print(f"  {name} against map-ont 400: r = {r_:.3f}, median |difference| {d[n // 2]:.3f}, largest {d[-1]:.3f}, "
          f"{sum(flip)} genes change side of 0.8 ({sum(f and q for f, q in zip(flip, dis))} disease genes)")
