#!/usr/bin/env python3
"""Primary records of a SAM stream: read, contig, start, end, MAPQ, alignment score, divergence, number of pieces."""
import sys, re
for l in sys.stdin:
    f = l.rstrip("\n").split("\t")
    end = int(f[3]) + sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", f[5]))
    t = {x[:2]: x[5:] for x in f[11:]}
    print(f[0], f[2], f[3], end, f[4], t.get("AS", "0"), t.get("de", "nan"), 1 + (t["SA"].count(";") if "SA" in t else 0), len(f[9]), sep="\t")
