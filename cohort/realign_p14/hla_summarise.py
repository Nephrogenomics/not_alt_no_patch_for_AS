#!/usr/bin/env python3
"""HLA genes, real reads: per gene, depth and SNVs lost for each --alt-drop value and for bwa mem on 150-base fragments;
per group of reads, divergence from the primary assembly and from the contig preferred. Aggregated over libraries.
usage: hla_summarise.py OUT_DIR by_gene.tsv reads.txt"""
import sys, glob, collections, statistics as st
O, f_gene, f_reads = sys.argv[1:]
D = collections.defaultdict(dict); genes = []
for f in sorted(glob.glob(O + "/*.genes.tsv")):
    for l in list(open(f))[1:]:
        c, g, cfg, d20, d1, s, k = l.split("\t"); D[(g, cfg)][c] = (float(d20), int(s), int(k))
        if g not in genes: genes.append(g)
MM = ["full", "alt015", "alt030", "alt050", "alt080"]; BW = ["bwa_full", "bwa_alt"]
NAME = {"full": "default", "alt015": "alt_drop_0.15", "alt030": "alt_drop_0.30", "alt050": "alt_drop_0.50", "alt080": "alt_drop_0.80", "bwa_full": "bwa_no_list", "bwa_alt": "bwa_list"}
def ratio(g, cfg, ref):
    r = [D[(g, cfg)][c][0] / D[(g, ref)][c][0] for c in D[(g, ref)] if D[(g, ref)][c][0] >= 8]
    return "%.2f" % st.median(r) if len(r) >= 3 else "NA"
def lost(sel, cfg, ref):
    tot = sum(v[1] for g in genes if sel(g) for v in D[(g, ref)].values())
    return tot, ("%.1f" % (100 - 100 * sum(v[2] for g in genes if sel(g) for v in D[(g, cfg)].values()) / tot) if tot else "NA")
with open(f_gene, "w") as o:
    o.write("gene\tlibraries_depth8\tmedian_depth_primary\t" + "\t".join("depth_ratio_" + NAME[c] for c in MM + BW) + "\tsnv_primary\t"
            + "\t".join("snv_lost_pct_" + NAME[c] for c in MM) + "\tsnv_primary_fragments\t" + "\t".join("snv_lost_pct_" + NAME[c] for c in BW) + "\n")
    rows = [(g, (lambda x, g=g: x == g)) for g in genes] + [("all HLA genes", lambda x: x.startswith("HLA"))]
    for g, sel in rows:
        one = g in genes
        n = sum(v[0] >= 8 for v in D[(g, "prim")].values()) if one else "NA"
        dp = "%.0f" % st.median(v[0] for v in D[(g, "prim")].values()) if one else "NA"
        o.write("\t".join(map(str, [g, n, dp] + [ratio(g, c, "prim") if one else "NA" for c in MM] + [ratio(g, c, "bwa_prim") if one else "NA" for c in BW]
                              + [lost(sel, "full", "prim")[0]] + [lost(sel, c, "prim")[1] for c in MM] + [lost(sel, "bwa_full", "bwa_prim")[0]] + [lost(sel, c, "bwa_prim")[1] for c in BW])) + "\n")
R = []
for f in sorted(glob.glob(O + "/*.reads.tsv")):
    fh = open(f); h = fh.readline().rstrip("\n").split("\t")
    R += [dict(zip(h, l.rstrip("\n").split("\t"))) for l in fh]
STEP = [("alt015", "0.15"), ("alt030", "0.30"), ("alt050", "0.50"), ("alt080", "0.80")]
def group(r):
    if r["class_full"] == "primary": return "on the primary assembly by default"
    for c, v in STEP:
        if r["class_" + c] == "primary": return "on a contig by default, back on the primary assembly from --alt-drop " + v
    return "on a contig at every --alt-drop value"
with open(f_reads, "w") as o:
    o.write("set\tgroup\treads\tmedian_divergence_primary_pct\tmedian_divergence_full_pct\tmedian_score_primary_over_full\tin_pieces_primary_pct\tin_pieces_full_pct\n")
    for name, sel in (("HLA genes", lambda g: g.startswith("HLA")), ("CFB and ADAMTS13", lambda g: g in ("CFB", "ADAMTS13")), ("C4A and C4B", lambda g: g in ("C4A", "C4B"))):
        G = collections.defaultdict(list)
        for r in R:
            if sel(r["gene"]): G[group(r)].append(r)
        order = ["on the primary assembly by default"] + ["on a contig by default, back on the primary assembly from --alt-drop " + v for c, v in STEP] + ["on a contig at every --alt-drop value"]
        for k in order:
            x = G.get(k, [])
            if not x: o.write(f"{name}\t{k}\t0\tNA\tNA\tNA\tNA\tNA\n"); continue
            o.write("%s\t%s\t%d\t%.1f\t%.1f\t%.2f\t%.0f\t%.0f\n" % (name, k, len(x), 100 * st.median(float(r["div_primary"]) for r in x), 100 * st.median(float(r["div_full"]) for r in x),
                    st.median(int(r["score_primary"]) / max(int(r["score_full"]), 1) for r in x), 100 * sum(int(r["pieces_primary"]) > 1 for r in x) / len(x), 100 * sum(int(r["pieces_full"]) > 1 for r in x) / len(x)))
