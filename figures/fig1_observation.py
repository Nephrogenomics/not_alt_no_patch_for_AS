#!/usr/bin/env python3
"""Figure 1: the observation. Samples sequenced before the capture-reference change (Sept 2022 - early May 2026)
against the whole-genome controls. Reads Supplementary Data 2 only. Usage: fig1_observation.py <supplementary data dir> <out dir>"""
import csv, os, sys, statistics as st, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
def supp(D, n, stem):
    """Supplementary Data n, under its submission name or its earlier 'Additional file' name."""
    import glob, os
    for p in (f"Supplementary_Data_{n}_{stem}", f"Additional_file_{n}_{stem}"):
        hit = glob.glob(os.path.join(D, p + "*"))
        if hit: return hit[0]
    raise SystemExit(f"Supplementary Data {n} ({stem}) not found in {D}")
D, OUT = sys.argv[1], sys.argv[2]
A = list(csv.DictReader(open(supp(D, 2, "sample_index")), delimiter="\t"))
P = [r for r in A if r["code"].startswith("P") and r["excluded_from_analysis"] == "no" and r["capture_reference_period"] != "after switch"]
S = [r for r in A if r["code"].startswith("S")]
ratio = lambda r: float(r["CFB_R32_DP"]) / float(r["median_control_DP"])
# one colour per measure, the same in both groups (the group is on the x axis), so that the legend matches every bar
CFB_C, PAN_C, INK, MUTED, GREY = "#4b4f6b", "#b9bbcb", "#1a1a1a", "#6b6b6b", "#c8c8c8"
plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GREY, "xtick.color": MUTED, "ytick.color": MUTED})
r_ = lambda v: int(v + 0.5)
fig, ax = plt.subplots(1, 2, figsize=(6.69, 2.55), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=.42))
groups = [("adaptive sampling\nSept 2022 - May 2026\n(n = %d)" % len(P), P, CFB_C), ("whole genome\n(n = %d)" % len(S), S, CFB_C)]
a = ax[0]
for i, (lab, g, col) in enumerate(groups):
    cfb = st.median(float(r["CFB_R32_DP"]) for r in g); pan = st.median(float(r["median_control_DP"]) for r in g)
    a.bar(i - .19, cfb, .36, color=CFB_C); a.bar(i + .19, pan, .36, color=PAN_C)
    a.text(i - .19, cfb + 1, "%d×" % r_(cfb), ha="center", fontsize=6.5); a.text(i + .19, pan + 1, "%d×" % r_(pan), ha="center", fontsize=6.5)
a.axhline(10, ls="--", lw=.8, color=MUTED); a.text(1.58, 11, "DP = 10", fontsize=6, color=MUTED, ha="right")
a.set_ylim(0, 64); a.set_xticks([0, 1]); a.set_xticklabels([g[0] for g in groups], fontsize=6.3); a.set_ylabel("median depth (×)")
from matplotlib.patches import Patch
a.legend(handles=[Patch(color=CFB_C, label="CFB R32Q"), Patch(color=PAN_C, label="non-MHC panel genes")], fontsize=6, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.0))
a.set_title("a   CFB against the panel", loc="left", fontsize=7.5, fontweight="bold")
b = ax[1]; rng = np.random.default_rng(1)
for i, (lab, g, col) in enumerate(groups):
    v = [ratio(r) for r in g]; b.scatter(i + rng.uniform(-.18, .18, len(v)), v, s=6, color=col, alpha=.65, lw=0)
    b.plot([i - .26, i + .26], [st.median(v)] * 2, color=INK, lw=2); b.text(i, 1.93, "%.2f" % st.median(v), ha="center", fontsize=8, fontweight="bold")
    b.text(i, 1.84, "n = %d" % len(v), ha="center", fontsize=6.5, color=MUTED)
p = mannwhitneyu([ratio(r) for r in P], [ratio(r) for r in S], alternative="two-sided").pvalue
b.axhline(1, ls=":", color=MUTED, lw=.8); b.set_ylim(-.05, 2.02); b.set_xticks([0, 1]); b.set_xticklabels([g[0] for g in groups], fontsize=6.3)
b.set_ylabel("single-site CFB ratio"); b.set_title("b   CFB / median of four non-MHC panel genes", loc="left", fontsize=7.5, fontweight="bold")
b.text(.5, 1.45, "Mann-Whitney p < 0.001" if p < 0.001 else "Mann-Whitney p = %.3f" % p, ha="center", fontsize=6.3, color=MUTED)   # exact value in the legend
z = sum(float(r["CFB_R32_DP"]) == 0 for r in P); b.annotate("%d at depth 0" % z, xy=(.12, .0), xytext=(.55, .25), fontsize=6, color=MUTED, arrowprops=dict(arrowstyle="->", color=MUTED, lw=.6))
for ext in ("pdf", "png"): fig.savefig(os.path.join(OUT, "Figure1." + ext), dpi=300, bbox_inches="tight")
print("Fig1 n AS=%d WGS=%d p=%.1e zeros=%d" % (len(P), len(S), p, z))
