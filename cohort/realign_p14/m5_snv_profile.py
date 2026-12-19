#!/usr/bin/env python3
"""Are the SNVs lost on hg38.p14 true variants? Compares the sites lost in every carrier with the sites kept in every
carrier: transition/transversion ratio and frequency across libraries.
usage: m5_snv_profile.py snv_counts.tsv.gz m5_genes.bed realreads_p14_genes.tsv > realreads_p14_snv_profile.txt"""
import sys, gzip, csv, collections
counts, bed, genes = sys.argv[1:4]
cls = {x["gene"]: x["class"] for x in csv.DictReader(open(genes), delimiter="\t")}
by = collections.defaultdict(list)
for l in open(bed):
    c, a, b, g = l.split()[:4]
    if g in cls: by[c].append((int(a), int(b), g))
TI = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
S = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0, 0, 0, 0])); libs = None
for l in gzip.open(counts, "rt"):
    if l[0] == "#": libs = int(l.split()[1]); continue
    c, p, r, a, n, lf, la = l.split(); p, n, lf = int(p), int(n), int(lf)
    gs = sorted(g for s, e, g in by.get(c, ()) if s < p <= e)
    if not gs: continue
    k = "HLA" if gs[0].startswith("HLA") else cls[gs[0]].split("+")[0]
    st = "lost" if lf == n else ("kept" if lf == 0 else "mixed")
    for kk in (k, "all_non_HLA" if k != "HLA" else None):
        if kk is None: continue
        x = S[kk][st]; x[0] += 1
        if "," not in a: x[1 if (r, a) in TI else 2] += 1
        x[3] += n >= libs - 2; x[4] += n == 1
print(f"libraries: {libs}. Sites with an SNV on the primary assembly, by what happens on hg38.p14 with minimap2 by default:")
print("kept = still called in every carrier; lost = called in no carrier; mixed = neither")
print("class\tstatus\tsites\tTi/Tv\tshare_in_all_but_2_libraries_or_more\tshare_seen_in_one_library")
for k in ("alt", "fix", "novel", "all_non_HLA", "HLA"):
    for st in ("kept", "lost", "mixed"):
        x = S[k][st]
        if x[0]: print(k, st, x[0], "%.2f" % (x[1] / max(x[2], 1)), "%.1f%%" % (100 * x[3] / x[0]), "%.1f%%" % (100 * x[4] / x[0]), sep="\t")
