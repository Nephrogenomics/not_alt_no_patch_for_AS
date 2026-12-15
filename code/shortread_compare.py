#!/usr/bin/env python3
"""Short paired reads (2 x L bases) against the same references as fulllen_alt_aware.py.

Simulates N fragments per gene (primary haplotype, insert ~ N(400, 50), substitutions at --error-rate) and aligns them
with minimap2 -ax sr. Usable read: primary alignment on the gene (right chromosome, within 1 kb), MAPQ >= 1.
Each --ref is NAME=FASTA[,alt]; with ",alt" the list of non-primary contigs is passed through --alt.
NAME=bwa:INDEX[,alt] aligns with bwa mem instead. With ",alt", INDEX.alt (the non-primary contig names) is written and
bwa mem runs in its ALT-aware mode; without it, bwa mem runs with -j (ALT contigs treated as primary assembly).
",alt=FILE" (bwa only) writes INDEX.alt from FILE instead, e.g. the 261 original GRCh38 ALT contigs without the patches.
The reads are regenerated identically at each run (fixed seed), so references can be added in later runs.
"""
import argparse, collections, random, subprocess, sys
import pysam
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--ref", action="append", required=True); ap.add_argument("--source", required=True)
ap.add_argument("--primary-fai", required=True); ap.add_argument("--loci", required=True)
ap.add_argument("--length", type=int, default=150); ap.add_argument("--n", type=int, default=100)
ap.add_argument("--error-rate", type=float, default=0.002); ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--out", required=True); a = ap.parse_args()
fa = pysam.FastaFile(a.source); rng = random.Random(1); L = a.length
rc = str.maketrans("ACGTN", "TGCAN"); where = {}
def err(s): return "".join(rng.choice([x for x in "ACGT" if x != c]) if rng.random() < a.error_rate else c for c in s)
with open(a.out + "_1.fa", "w") as f1, open(a.out + "_2.fa", "w") as f2:
    k = 0
    for l in open(a.loci):
        c, s, e, n = l.rstrip("\n").split("\t")[:4]; s, e = int(s), int(e); where[n] = (c, s, e); g = fa.fetch(c, s, e).upper()
        for _ in range(a.n):
            ins = max(L, int(rng.gauss(400, 50))); p = rng.randint(0, max(0, len(g) - ins)); fr = g[p:p + ins]
            if fr.count("N") > 5 or len(fr) < L: continue
            x, y = fr[:L], fr[-L:].translate(rc)[::-1]
            if rng.random() < .5: x, y = y, x
            k += 1; f1.write(f">r{k}__{n}\n{err(x)}\n"); f2.write(f">r{k}__{n}\n{err(y)}\n")
prim = {l.split("\t")[0] for l in open(a.primary_fai)}; res = {}
for spec in a.ref:
    name, path = spec.split("=", 1); extra = []; altfile = None
    if ",alt=" in path: path, altfile = path.split(",alt=")
    aware = altfile is not None or path.endswith(",alt"); path = path[:-4] if path.endswith(",alt") else path
    if path.startswith("bwa:"):
        path = path[4:]; fai = path + ".fai"
        if altfile: open(path + ".alt", "w").write(open(altfile).read())
        elif aware: open(path + ".alt", "w").write("".join(l.split("\t")[0] + "\n" for l in open(fai) if l.split("\t")[0] not in prim))
        cmd = ["bwa", "mem", "-t", str(a.threads)] + ([] if aware else ["-j"]) + [path, a.out + "_1.fa", a.out + "_2.fa"]
    else:
        if aware:
            lst = a.out + ".alt_names.txt"; extra = ["--alt", lst]
            open(lst, "w").write("".join(l.split("\t")[0] + "\n" for l in open(path + ".fai") if l.split("\t")[0] not in prim))
        cmd = ["minimap2", "-ax", "sr", "--secondary=no", "-t", str(a.threads)] + extra + [path, a.out + "_1.fa", a.out + "_2.fa"]
    p = subprocess.Popen(cmd,
                         stdout=subprocess.PIPE, stderr=open(f"{a.out}.{name}.log", "w"), text=True)
    c = collections.defaultdict(lambda: [0, 0, 0])
    for l in p.stdout:
        if l[0] == "@": continue
        f = l.split("\t", 6)
        if int(f[1]) & 0x900: continue
        n = f[0].split("__", 1)[1]; ch, s, e = where[n]; x = c[n]; x[0] += 1
        on = f[2] == ch and s - 1000 <= int(f[3]) <= e + 1000; x[1] += on; x[2] += on and int(f[4]) >= 1
    assert p.wait() == 0
    res[name] = c; t = sum(v[0] for v in c.values())
    print(f"{L} b {name}: reads {t} on gene {sum(v[1] for v in c.values())/t:.3f} usable {sum(v[2] for v in c.values())/t:.3f} genes<0.8 {sum(v[2]/v[0]<.8 for v in c.values())}", flush=True)
with open(a.out + ".tsv", "w") as o:
    o.write("locus\t" + "\t".join(res) + "\n")
    for n in where: o.write(n + "\t" + "\t".join(f"{res[r][n][2]/res[r][n][0]:.3f}" if res[r][n][0] else "NA" for r in res) + "\n")
