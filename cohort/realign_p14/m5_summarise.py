#!/usr/bin/env python3
"""All libraries: per group (N = adaptive sampling without ALT, panel genes; W = whole genomes, all genes with a contig)."""
import csv, glob, collections, statistics as st, os, sys
OUT = sys.argv[1] if len(sys.argv) > 1 else 'out'
D = os.path.dirname(os.path.abspath(__file__))
cls = {l.split("\t")[3]: l.split("\t")[4] for l in open(f"{D}/m5_genes.bed")}
rows = collections.defaultdict(list)
for f in sorted(glob.glob(f"{D}/{OUT}/*.genes.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"): rows[r["code"][0]].append(r)
out = open(f"{D}/m5_gene_summary_{OUT}.tsv", "w")
out.write("group\tgene\tclass\tn_libraries\tmedian_depth_primary\tmedian_ratio_p14\tmedian_ratio_p14_alt\tmedian_ratio5_p14\tmedian_ratio1_p14\tmedian_ratio1_p14_alt\tmedian_ratio5_p14_alt\tsnv_primary\tsnv_lost_p14\tsnv_lost_p14_alt\tsnv_new_p14\tsnv_new_p14_alt\n")
for g, R in rows.items():
    libs = sorted({r["code"] for r in R}); print(f"\n== group {g}: {len(libs)} libraries")
    per = collections.defaultdict(list)
    for r in R:
        if float(r["depth_primary"]) >= 8: per[r["gene"]].append(r)
    G = {}
    for gene, v in per.items():
        if len(v) < 3: continue
        f = lambda k, d="depth_primary": st.median(float(r[k]) / float(r[d]) for r in v)
        s = lambda k: sum(int(r[k]) for r in v)
        G[gene] = (len(v), st.median(float(r["depth_primary"]) for r in v), f("depth_p14"), f("depth_p14_alt"), f("depth5_p14", "depth5_primary") if all(float(r["depth5_primary"]) > 0 for r in v) else float("nan"),
                   f("depth1_p14", "depth1_primary") if all(float(r["depth1_primary"]) > 0 for r in v) else float("nan"), f("depth1_p14_alt", "depth1_primary") if all(float(r["depth1_primary"]) > 0 for r in v) else float("nan"), f("depth5_p14_alt", "depth5_primary") if all(float(r["depth5_primary"]) > 0 for r in v) else float("nan"),
                   s("snv_primary"), s("snv_primary") - s("snv_kept_p14"), s("snv_primary") - s("snv_kept_p14_alt"), s("snv_new_p14"), s("snv_new_p14_alt"))
        out.write(f"{g}\t{gene}\t{cls[gene]}\t" + "\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in G[gene]) + "\n")
    print(f"genes with depth >= 8 on the primary assembly in >= 3 libraries: {len(G)}")
    for name, i in (("hg38.p14", 2), ("hg38.p14 --alt", 3)):
        v = [x[i] for x in G.values()]
        print(f"  {name:15s} depth ratio (MAPQ >= 20): median {st.median(v):.2f}; genes < 0.8: {sum(x < .8 for x in v)}; < 0.5: {sum(x < .5 for x in v)}; < 0.2: {sum(x < .2 for x in v)}")
    for nm, i in (("hg38.p14, MAPQ >= 1", 5), ("--alt, MAPQ >= 1", 6), ("--alt, MAPQ >= 5", 7)):
        v = [x[i] for x in G.values() if x[i] == x[i]]
        print(f"  {nm:22s} depth ratio: median {st.median(v):.2f}; genes < 0.8: {sum(x < .8 for x in v)}; < 0.5: {sum(x < .5 for x in v)}; < 0.2: {sum(x < .2 for x in v)}")
    v = [x[4] for x in G.values() if x[4] == x[4]]
    print(f"  hg38.p14        depth ratio (MAPQ >= 5):  median {st.median(v):.2f}; genes < 0.8: {sum(x < .8 for x in v)}; < 0.5: {sum(x < .5 for x in v)}")
    for c in ("all",) + tuple(sorted({cls[k] for k in G})):
        k = [x for gname, x in G.items() if c == "all" or cls[gname] == c]
        a = sum(x[8] for x in k)
        if a: print(f"  SNVs, class {c:14s} genes {len(k):5d}  on primary {a:8d}  lost on hg38.p14 {sum(x[9] for x in k):7d} ({100*sum(x[9] for x in k)/a:.1f} %)  lost with --alt {sum(x[10] for x in k):6d} ({100*sum(x[10] for x in k)/a:.1f} %)  new on p14 {sum(x[11] for x in k)}  new with --alt {sum(x[12] for x in k)}")
    tot = collections.defaultdict(lambda: [0, 0, 0])
    for r in R:
        t = tot[r["code"]]; t[0] += int(r["snv_primary"]); t[1] += int(r["snv_primary"]) - int(r["snv_kept_p14"]); t[2] += int(r["snv_primary"]) - int(r["snv_kept_p14_alt"])
    v = [100 * t[1] / t[0] for t in tot.values() if t[0]]; w = [100 * t[2] / t[0] for t in tot.values() if t[0]]
    print(f"  per library: SNVs on primary median {st.median(t[0] for t in tot.values()):.0f}; lost on hg38.p14 median {st.median(v):.1f} % (range {min(v):.1f}-{max(v):.1f}); with --alt median {st.median(w):.1f} % (range {min(w):.1f}-{max(w):.1f})")
off = collections.defaultdict(list)
for f in glob.glob(f"{D}/{OUT}/*.offprimary.tsv"):
    for l in open(f):
        c, a, t = l.split("\t"); off[c].append(100 * int(a) / max(1, int(t)))
for c, v in off.items(): print(f"reads with their primary alignment on an ALT or patch contig, {c}: median {st.median(v):.1f} % (range {min(v):.1f}-{max(v):.1f}), {len(v)} libraries")
