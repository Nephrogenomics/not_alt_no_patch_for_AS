#!/usr/bin/env python3
"""Figure 8: real reads of clinical libraries re-aligned to hg38.p14, with and without minimap2 --alt.

Reads results/realreads_p14_genes.tsv (cohort/realign_p14, one row per panel gene with a counterpart contig: medians over
the libraries captured without ALT contigs, and SNV counts summed over them) and results/fulllen_mapq_genes.tsv
(simulated 6-kb reads, code/fulllen_mapq.py). No individual data.
Usage: fig8_real_reads.py results/realreads_p14_genes.tsv results/fulllen_mapq_genes.tsv <out stem>
"""
import csv, sys, statistics as st
import numpy as np, matplotlib
matplotlib.use("Agg"); matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt
real, sim, out = sys.argv[1:4]
R = []; seen = set()
for r in csv.DictReader(open(real), delimiter="\t"):
    if r["gene"] not in seen: seen.add(r["gene"]); R.append(r)
S = {r["gene"]: r for r in csv.DictReader(open(sim), delimiter="\t")}
hla = lambda r: r["gene"].startswith("HLA-")
OTH, HLA, INK, MUTED, GRID = "#4b4f6b", "#b4572e", "#1a1a1a", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#888",
                     "xtick.color": INK, "ytick.color": INK})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.75), gridspec_kw=dict(width_ratios=[1.25, 1.0, 1.1], wspace=.48))
rng = np.random.default_rng(1)

# a  depth per gene, relative to the primary assembly alone
a = ax[0]
for i, col in enumerate(("median_ratio_p14", "median_ratio_p14_alt")):
    for j, (grp, c, lab) in enumerate(((lambda r: not hla(r), OTH, "other genes"), (hla, HLA, "HLA genes"))):
        v = [min(float(r[col]), 1.3) for r in R if grp(r)]; x = i + (j - .5) * .42
        a.scatter(x + rng.uniform(-.15, .15, len(v)), v, s=7, color=c, alpha=.7, lw=0, label=f"{lab} (n = {len(v)})" if i == 0 else None)
        m = st.median(v); a.plot([x - .19, x + .19], [m, m], color=INK, lw=1.6); a.text(x, 1.3, "%.2f" % m, ha="center", fontsize=6.5, color=c, fontweight="bold")
a.axhline(1, ls=":", color=MUTED, lw=.8); a.set_ylim(-.04, 1.62); a.set_yticks([0, .2, .4, .6, .8, 1.0]); a.set_xlim(-.6, 1.6)
a.set_xticks([0, 1]); a.set_xticklabels(["hg38.p14\ndefault", "hg38.p14\nwith --alt"]); a.set_ylabel("depth relative to primary assembly\n(MAPQ ≥ 20, median of libraries)")
a.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.02), ncol=2, handletextpad=.1, columnspacing=.6)
a.set_title("a   depth per gene", loc="left", fontsize=7.5, fontweight="bold")

# b  SNVs called on the primary assembly that are lost
b = ax[1]
def lost(rows, k): return 100 * sum(int(r[k]) for r in rows) / sum(int(r["snv_primary"]) for r in rows)
groups = (("other\ngenes", [r for r in R if not hla(r)], OTH), ("HLA\ngenes", [r for r in R if hla(r)], HLA))
for i, (lab, rows, c) in enumerate(groups):
    for j, (k, al) in enumerate((("snv_lost_p14", 1.0), ("snv_lost_p14_alt", .45))):
        v = lost(rows, k); x = i + (j - .5) * .4
        b.bar(x, v, .36, color=c, alpha=al); b.text(x, v + 2, ("%.0f%%" if v >= 10 else "%.1f%%") % v, ha="center", fontsize=6.5)
b.set_ylim(0, 108); b.set_xticks([0, 1]); b.set_xticklabels([g[0] for g in groups]); b.set_ylabel("SNVs lost (%)")
b.yaxis.grid(True, color=GRID, lw=.6); b.set_axisbelow(True)
from matplotlib.patches import Patch
b.legend(handles=[Patch(color=MUTED, label="default"), Patch(color=MUTED, alpha=.45, label="with --alt")], fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.0), ncol=2, columnspacing=.8, handlelength=1.2)
b.set_title("b   variants", loc="left", fontsize=7.5, fontweight="bold")

# c  real against simulated reads, default alignment, MAPQ >= 5
c = ax[2]
for grp, col in ((lambda r: not hla(r), OTH), (hla, HLA)):
    P = [(float(S[r["gene"]]["p14_q5"]), min(float(r["median_ratio5_p14"]), 1.05)) for r in R if grp(r) and r["gene"] in S and r["median_ratio5_p14"] != "nan"]
    c.scatter([x + rng.uniform(-.012, .012) for x, _ in P], [y + rng.uniform(-.012, .012) for _, y in P], s=8, color=col, alpha=.65, lw=0)
c.plot([0, 1], [0, 1], ls=":", color=MUTED, lw=.8); c.set_xlim(-.05, 1.08); c.set_ylim(-.05, 1.08)
c.set_xlabel("simulated reads: usable fraction"); c.set_ylabel("real reads: depth relative\nto primary assembly")
c.text(.05, .93, "hg38.p14, default\nMAPQ ≥ 5", fontsize=6, color=MUTED, ha="left", va="top", transform=c.transAxes)
c.set_title("c   real against simulated", loc="left", fontsize=7.5, fontweight="bold")
for ext in ("pdf", "png"): fig.savefig(f"{out}.{ext}", dpi=300, bbox_inches="tight")
nh = [r for r in R if not hla(r)]; h = [r for r in R if hla(r)]
print("genes", len(R), "other", len(nh), "HLA", len(h), "| SNV lost other %.1f / %.1f, HLA %.1f / %.1f" % (lost(nh, "snv_lost_p14"), lost(nh, "snv_lost_p14_alt"), lost(h, "snv_lost_p14"), lost(h, "snv_lost_p14_alt")))
