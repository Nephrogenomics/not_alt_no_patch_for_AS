#!/usr/bin/env python3
"""One library: per gene and alignment, depth and SNVs; per read, where it goes and its score on the primary and on the full assembly."""
import sys, collections
code, T, bed, out = sys.argv[1:]
genes = [l.rstrip("\n").split("\t") for l in open(bed)]
MM = ["prim", "full", "alt015", "alt030", "alt050", "alt080"]; BW = ["bwa_prim", "bwa_full", "bwa_alt"]
def col(q, cfg): return [int(x) for x in open(f"{T}/c.{q}.{cfg}")]
def snvs(cfg):
    by = collections.defaultdict(set)
    for l in open(f"{T}/{cfg}.snv.tsv"):
        c, p, r, a = l.rstrip("\n").split("\t")
        for i, (gc, ga, gb, g) in enumerate(genes):
            if gc == c and int(ga) < int(p) <= int(gb): by[i].add((c, p, r, a))
    return by
with open(f"{out}/{code}.genes.tsv", "w") as o:
    o.write("code\tgene\tconfig\tdepth_q20\tdepth_q1\tsnv\tsnv_of_reference_kept\n")
    for group in (MM, BW):
        ref = snvs(group[0])
        for cfg in group:
            c20, c1, s = col(20, cfg), col(1, cfg), snvs(cfg)
            for i, (gc, ga, gb, g) in enumerate(genes):
                span = int(gb) - int(ga)
                o.write("%s\t%s\t%s\t%.2f\t%.2f\t%d\t%d\n" % (code, g, cfg, c20[i] / span, c1[i] / span, len(s[i]), len(s[i] & ref[i])))
def reads(cfg):
    d = {}
    for l in open(f"{T}/{cfg}.reads.tsv"):
        f = l.rstrip("\n").split("\t"); d[f[0]] = f[1:]
    return d
R = {cfg: reads(cfg) for cfg in MM}
def cls(c): return "alt" if c.endswith("_alt") or c.endswith("_fix") else "primary"
with open(f"{out}/{code}.reads.tsv", "w") as o:      # no read name, no position, no sequence
    o.write("code\tgene\tlength\tscore_primary\tdiv_primary\tpieces_primary\tmapq_primary\tscore_full\tdiv_full\tpieces_full\tclass_full\t" + "\t".join("class_" + c for c in MM[2:]) + "\n")
    for name, p in R["prim"].items():
        g = next((x[3] for x in genes if x[0] == p[0] and int(x[1]) < int(p[2]) and int(p[1]) <= int(x[2])), None)
        f = R["full"].get(name)
        if g is None or f is None: continue
        o.write("\t".join([code, g, p[7], p[4], p[5], p[6], p[3], f[4], f[5], f[6], cls(f[0])] + [cls(R[c][name][0]) if name in R[c] else "unmapped" for c in MM[2:]]) + "\n")
with open(f"{out}/{code}.offprimary.tsv", "w") as o: o.write(open(f"{T}/offprimary.tsv").read())
