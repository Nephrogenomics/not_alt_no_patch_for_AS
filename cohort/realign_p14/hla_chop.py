#!/usr/bin/env python3
"""Cut reads into consecutive fragments of N bases (tail dropped); fragment names carry no read name."""
import sys, gzip
n = int(sys.argv[2]); k = 0
with gzip.open(sys.argv[1], "rt") as fh:
    while True:
        h = fh.readline()
        if not h: break
        s = fh.readline().strip(); fh.readline(); q = fh.readline().strip()
        for i in range(0, len(s) - n + 1, n):
            k += 1; sys.stdout.write("@f%d\n%s\n+\n%s\n" % (k, s[i:i + n], q[i:i + n]))
