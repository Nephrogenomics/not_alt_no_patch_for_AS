#!/usr/bin/env python3
"""Whole long reads outside adaptive sampling: how the mapping-quality threshold changes the usable fraction.

Takes the 6-kb reads simulated by code/fulllen_alt_aware.py (run code/run_fulllen.sh first) and aligns them with the
minimap2 command line to the primary assembly, to hg38.p14, and to hg38.p14 with --alt. A read is usable when its primary
alignment is on its gene with a mapping quality of at least 1, 5 or 20 (variant callers commonly require 5 to 20).
Run from the repository root. Output: results/fulllen_mapq_genes.tsv, one row per gene.
"""
import collections, subprocess, sys
fa, loci, out = "work/fulllen/altaware_p14_6kb.fa", "work/fulllen/loci_genes.bed", "results/fulllen_mapq_genes.tsv"
where = {f[3]: (f[0], int(f[1]), int(f[2])) for f in (l.rstrip("\n").split("\t") for l in open(loci))}
res = {}
for name, cmd in (("primary", ["work/p14/p14_primary.fa"]), ("p14", ["work/p14/p14_full.fa"]), ("p14_alt", ["--alt", "work/fulllen/altaware_p14_6kb.alt_names.txt", "work/p14/p14_full.fa"])):
    p = subprocess.Popen(["minimap2", "-ax", "map-ont", "--secondary=no", "-t", "8"] + cmd + [fa], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    c = collections.defaultdict(lambda: [0, 0, 0, 0])
    for l in p.stdout:
        if l[0] == "@": continue
        f = l.split("\t", 6)
        if int(f[1]) & 0x900: continue
        loc = f[0].split("__", 1)[1]; ch, s, e = where[loc]; x = c[loc]; x[0] += 1
        on = f[2] == ch and s - 7000 <= int(f[3]) <= e + 1000; q = int(f[4])
        x[1] += on and q >= 1; x[2] += on and q >= 5; x[3] += on and q >= 20
    assert p.wait() == 0; res[name] = c; n = sum(v[0] for v in c.values())
    print(name, "reads", n, " usable MAPQ>=1 %.3f  >=5 %.3f  >=20 %.3f" % tuple(sum(v[i] for v in c.values()) / n for i in (1, 2, 3)),
          "| genes < 0.8:", [sum(v[i] / v[0] < .8 for v in c.values()) for i in (1, 2, 3)], "| genes < 0.5:", [sum(v[i] / v[0] < .5 for v in c.values()) for i in (1, 2, 3)], flush=True)
with open(out, "w") as o:
    o.write("gene\tclass\t" + "\t".join(f"{n}_q{q}" for n in res for q in (1, 5, 20)) + "\n")
    for k in where:
        if res["primary"][k][0]: o.write("\t".join(k.split("|")[:2]) + "\t" + "\t".join(f"{res[n][k][i]/res[n][k][0]:.3f}" for n in res for i in (1, 2, 3)) + "\n")
