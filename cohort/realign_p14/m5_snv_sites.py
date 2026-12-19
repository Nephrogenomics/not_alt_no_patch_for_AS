#!/usr/bin/env python3
"""Per SNV site, over the libraries: carriers on the primary assembly, and carriers in whom the SNV is no longer called
on hg38.p14 by default and with --alt. Run in the working directory of m5_array.sbatch (reads tmp3/<code>/*.snv.tsv).
Output: chrom pos ref alt n_carriers n_lost_default n_lost_alt (no library name). The site list is not distributed."""
import glob, os, collections
n = collections.defaultdict(lambda: [0, 0, 0]); libs = 0
for d in sorted(glob.glob("tmp3/*")):
    if not os.path.exists(d + "/alt.snv.tsv"): continue
    libs += 1
    s = {cfg: {tuple(l.rstrip("\n").split("\t")[:4]) for l in open(d + "/" + cfg + ".snv.tsv")} for cfg in ("prim", "full", "alt")}
    for v in s["prim"]:
        c = n[v]; c[0] += 1; c[1] += v not in s["full"]; c[2] += v not in s["alt"]
print("#libraries", libs)
for v, c in sorted(n.items()): print(*v, *c, sep="\t")
