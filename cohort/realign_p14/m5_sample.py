#!/usr/bin/env python3
"""One library: per gene, mean depth (MAPQ >= 20 and >= 5) and SNVs under the three alignments."""
import sys, bisect, collections
code, T, bed = sys.argv[1:]
genes = [l.rstrip("\n").split("\t") for l in open(bed)]
by = collections.defaultdict(list)
for c, a, b, g in genes: by[c].append((int(a), int(b), g))
def genes_at(c, p): return {g for a, b, g in by.get(c, ()) if a < p <= b}    # a gene listed twice (two intervals) counts once
cov = {}
for q in ("20", "5", "1"):
    for l in open(f"{T}/cov{q}.tsv"):
        f = l.rstrip("\n").split("\t"); span = int(f[2]) - int(f[1])
        cov.setdefault((f[3], q), [int(x) / span for x in f[4:7]])        # first interval of the gene
snv = {}
for cfg in ("prim", "full", "alt"):
    s = set()
    for l in open(f"{T}/{cfg}.snv.tsv"):
        c, p, r, a, gt = l.rstrip("\n").split("\t"); s.add((c, int(p), r, a))
    snv[cfg] = s
n = collections.defaultdict(lambda: [0] * 5)
for v in snv["prim"]:
    for g in genes_at(v[0], v[1]):
        n[g][0] += 1; n[g][1] += v in snv["full"]; n[g][2] += v in snv["alt"]
for i, cfg in ((3, "full"), (4, "alt")):
    for v in snv[cfg] - snv["prim"]:
        for g in genes_at(v[0], v[1]): n[g][i] += 1
print("code\tgene\tdepth_primary\tdepth_p14\tdepth_p14_alt\tdepth5_primary\tdepth5_p14\tdepth5_p14_alt\tdepth1_primary\tdepth1_p14\tdepth1_p14_alt\tsnv_primary\tsnv_kept_p14\tsnv_kept_p14_alt\tsnv_new_p14\tsnv_new_p14_alt")
done = set()
for c, a, b, g in genes:
    if g in done: continue
    done.add(g)
    print(code, g, *("%.2f" % x for x in cov[(g, "20")] + cov[(g, "5")] + cov[(g, "1")]), *n[g], sep="\t")
