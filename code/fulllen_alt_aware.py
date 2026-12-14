#!/usr/bin/env python3
"""Full-length long reads against GRCh38 with ALT contigs and patches, with and without minimap2 --alt.

Simulates N reads of --length bases per gene (primary haplotype, both strands, per-base --error-rate), aligns them
with the minimap2 command line (map-ont) and reports the fraction usable for variant calling on the primary
assembly: primary alignment on the right chromosome within 1 kb of the gene, MAPQ >= 1.
minimap2 --alt FILE takes the list of non-primary contigs; it is off by default.
"""
import argparse, collections, random, subprocess, sys, os, types
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import as_emulate as E
import pysam

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--ref", required=True); ap.add_argument("--primary-fai", required=True)
ap.add_argument("--loci", required=True); ap.add_argument("--length", type=int, default=6000)
ap.add_argument("--n", type=int, default=20); ap.add_argument("--error-rate", type=float, default=0.01)
ap.add_argument("--threads", type=int, default=8); ap.add_argument("--out", required=True)
a = ap.parse_args()
loci = [(f[3], f[0], int(f[1]), int(f[2])) for f in (l.rstrip("\n").split("\t") for l in open(a.loci))]
where = {n: (c, s, e) for n, c, s, e in loci}
fq = a.out + ".fa"
args = types.SimpleNamespace(source_ref=a.ref, seed=1, simulate=a.n, error_rate=a.error_rate)
with open(fq, "w") as o:
    for m in E.simulate(args, loci, [a.length]):
        o.write(f">{m['id']}__{m['locus']}\n{m['seq']}\n")
prim = {l.split("\t")[0] for l in open(a.primary_fai)}
alt = a.out + ".alt_names.txt"
open(alt, "w").write("".join(l.split("\t")[0] + "\n" for l in open(a.ref + ".fai") if l.split("\t")[0] not in prim))
res = {}
for mode, extra in (("default", []), ("alt_aware", ["--alt", alt])):
    p = subprocess.Popen(["minimap2", "-ax", "map-ont", "--secondary=no", "-t", str(a.threads)] + extra + [a.ref, fq],
                         stdout=subprocess.PIPE, stderr=open(a.out + f".{mode}.log", "w"), text=True)
    c = collections.defaultdict(lambda: [0, 0, 0, 0])     # n, on gene, usable, on non-primary contig
    for l in p.stdout:
        if l[0] == "@": continue
        f = l.split("\t", 6); fl = int(f[1])
        if fl & 0x900: continue
        loc = f[0].split("__", 1)[1]; ch, s, e = where[loc]; x = c[loc]; x[0] += 1
        on = f[2] == ch and s - a.length - 1000 <= int(f[3]) <= e + 1000
        x[1] += on; x[2] += on and int(f[4]) >= 1; x[3] += f[2] not in prim and f[2] != "*"
    assert p.wait() == 0
    res[mode] = c; n = sum(v[0] for v in c.values())
    print(mode, "reads", n, "on gene %.3f usable %.3f on ALT/patch %.3f" % tuple(sum(v[i] for v in c.values()) / n for i in (1, 2, 3)),
          "| genes < 0.8 usable:", sum(v[2] / v[0] < .8 for v in c.values()), flush=True)
with open(a.out + ".tsv", "w") as o:
    o.write("locus\tn\tusable_default\tusable_alt_aware\ton_contig_default\ton_contig_alt_aware\n")
    for k in where:
        d, w = res["default"][k], res["alt_aware"][k]
        if d[0]: o.write(f"{k}\t{d[0]}\t{d[2]/d[0]:.3f}\t{w[2]/w[0]:.3f}\t{d[3]/d[0]:.3f}\t{w[3]/w[0]:.3f}\n")
