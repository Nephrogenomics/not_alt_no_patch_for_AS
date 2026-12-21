#!/usr/bin/env python3
"""First bases (sequencing order) of the real reads at CFB, CD46 and C4 that have a MinKNOW record.
Usage: er2_extract.py cfb_reads.tsv samples_key.tsv samples.tsv REF PREFIX_LEN out.fq  (stays on the cluster)"""
import subprocess, sys, collections
reads, keyf, samf, ref, plen, out = sys.argv[1:7]; plen = int(plen)
code = {l.rstrip("\n").split("\t")[1]: l.split("\t")[0] for l in open(keyf)}
cram = {l.split("\t")[0]: l.rstrip("\n").split("\t")[3] for l in open(samf)}
want = collections.defaultdict(dict)
for l in open(reads):
    x = l.rstrip("\n").split("\t")
    if x[0] in code: want[code[x[0]]][x[2]] = x[1]
REG = ["chr6:31900000-32060000", "chr1:207700000-207850000"]
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
n = collections.Counter()
with open(out, "w") as o:
    for c in sorted(want):
        if c not in cram: n["no_cram"] += 1; continue
        p = subprocess.Popen(["samtools", "view", "-F", "0x904", "--reference", ref, cram[c]] + REG, stdout=subprocess.PIPE, text=True)
        seen = set()
        for l in p.stdout:
            x = l.split("\t", 11)
            rid = x[0]
            if rid not in want[c] or rid in seen: continue
            seen.add(rid); s = x[9]; q = x[10]
            if int(x[1]) & 16: s = s.translate(comp)[::-1]; q = q[::-1]
            if len(s) < 100: n["short"] += 1; continue
            o.write(f"@{c}|{want[c][rid]}|{rid}|{len(s)}\n{s[:plen]}\n+\n{q[:plen] if q != '*' else 'I' * len(s[:plen])}\n")
            n["written"] += 1
        p.wait(); n["libraries"] += 1; n["rc_fail"] += (p.returncode != 0)
print(dict(n))
