#!/usr/bin/env python3
"""results/p14_gene_keep.tsv from the hg38.p14 emulation (results/emu_p14_summary.tsv, written by code/run_p14.sh).

One row per gene, reads simulated from the primary haplotype: keep-rate under the primary-hit rule against each capture
reference, with its Wilson 95 % interval, and keep-rate under the readfish rule against hg38.p14. An identical copy
leaves a keep-rate close to 0.5, so a count of genes "below 0.5" depends on the draw; counts below 0.8, or counts of
genes whose whole interval lies below a threshold, do not.
Usage: p14_gene_keep.py results/emu_p14_summary.tsv results/p14_genes.bed data/CKD_SU_V6_no_alt.bed results/p14_gene_keep.tsv
"""
import collections, csv, math, sys
summ, genes_bed, panel_bed, out = sys.argv[1:5]
REFS = ["primary", "plus_ALT", "plus_fix", "plus_novel", "hg38.p14"]


def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


K = collections.defaultdict(dict); RF = {}; order = []
for r in csv.DictReader(open(summ), delimiter="\t"):
    g, cl, hap = r["locus"].split("|")
    if hap != "primary" or (cl == "control" and g == "CFB"): continue      # CFB is listed with its ALT class
    if (g, cl) not in K: order.append((g, cl))
    n = int(r["n"])
    if r["rule"] == "primary": K[(g, cl)][r["ref"]] = (round(float(r["keep_rate"]) * n), n)
    if r["rule"] == "readfish" and r["ref"] == "hg38.p14": RF[(g, cl)] = float(r["keep_rate"])
pos = {}
for l in open(genes_bed):
    if l[0] != "#":
        f = l.split("\t"); pos.setdefault(f[3], (f[0], f[1], f[2]))
pos.update({"C3": ("chr19", "6677704", "6730562"), "CD46": ("chr1", "207752038", "207795516")})
panel = collections.defaultdict(list)
for l in open(panel_bed):
    f = l.split()
    if len(f) >= 3: panel[f[0]].append((int(f[1]), int(f[2])))
with open(out, "w") as o:
    o.write("gene\tchrom\tstart\tend\tcounterpart_class\tin_CKD_SU_V6\t" + "\t".join(f"keep_primaryhit_{r}" for r in REFS)
            + "\tkeep_readfish_hg38.p14\tmolecules\t" + "\t".join(f"ci95_low_{r}\tci95_high_{r}" for r in REFS) + "\n")
    for g, cl in sorted(order, key=lambda x: (x[1] == "control", x[0])):
        c, a, b = pos[g]; inp = any(s < int(b) and int(a) < e for s, e in panel.get(c, ()))
        k = K[(g, cl)]
        o.write(f"{g}\t{c}\t{a}\t{b}\t{cl}\t{'yes' if inp else 'no'}\t" + "\t".join(f"{k[r][0]/k[r][1]:.3f}" for r in REFS)
                + f"\t{RF[(g, cl)]:.3f}\t{k['hg38.p14'][1]}\t" + "\t".join("%.3f\t%.3f" % wilson(*k[r]) for r in REFS) + "\n")
print("wrote", out, len(order), "genes")
