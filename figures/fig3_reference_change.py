#!/usr/bin/env python3
"""Figure 3: the single-site CFB ratio of every dated sample against its sequencing month, the capture-reference
change of 2026-05-12, the whole-genome controls as reference band, and the distribution of all 129 in the margin.
Reads Supplementary Data 2 only. Usage: fig3_reference_change.py <supplementary data dir> <out dir>"""
import csv, os, sys, statistics as st, numpy as np, matplotlib, datetime as dt
matplotlib.use("Agg"); import matplotlib.pyplot as plt
def supp(D, n, stem):
    """Supplementary Data n, under its submission name or its earlier 'Additional file' name."""
    import glob, os
    for p in (f"Supplementary_Data_{n}_{stem}", f"Additional_file_{n}_{stem}"):
        hit = glob.glob(os.path.join(D, p + "*"))
        if hit: return hit[0]
    raise SystemExit(f"Supplementary Data {n} ({stem}) not found in {D}")
D, OUT = sys.argv[1], sys.argv[2]
A = list(csv.DictReader(open(supp(D, 2, "sample_index")), delimiter="\t"))
P = [r for r in A if r["code"].startswith("P") and r["excluded_from_analysis"] == "no"]; S = [r for r in A if r["code"].startswith("S")]
ratio = lambda r: float(r["CFB_R32_DP"]) / float(r["median_control_DP"])
BLUE, ORANGE, INK, MUTED, GREY = "#1F6FEB", "#D1651A", "#1a1a1a", "#6b6b6b", "#c8c8c8"
plt.rcParams.update({"font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GREY, "xtick.color": MUTED, "ytick.color": MUTED})
rng = np.random.default_rng(1)
fig = plt.figure(figsize=(6.69, 2.95)); gs = fig.add_gridspec(1, 2, width_ratios=[5, 1], wspace=.04)
a = fig.add_subplot(gs[0]); h = fig.add_subplot(gs[1], sharey=a)
wg = [ratio(r) for r in S]; q1, q3 = np.percentile(wg, [25, 75])
a.axhspan(q1, q3, color=GREY, alpha=.35, lw=0); a.axhline(st.median(wg), color=MUTED, lw=.8)
a.text(dt.date(2022, 9, 1), q3 + .03, "whole-genome controls: median %.2f, IQR (n = %d)" % (st.median(wg), len(S)), fontsize=6, color=MUTED)
sw = dt.date(2026, 5, 12); a.axvline(sw, color=INK, lw=.8, ls="--")
a.text(sw - dt.timedelta(days=12), 1.69, "capture reference changed, 2026-05-12\nhs38DH → alt-free GIAB v3", fontsize=6, va="top", ha="right")
n = 0
for r in P:
    d = r["sequencing_date"]
    if not d[:4].isdigit(): continue
    n += 1; y, m = int(d[:4]), int(d[5:7]); swap = r["code"] in ("P109", "P110")
    x = dt.date(y, m, 1) + dt.timedelta(days=int(rng.uniform(3, 27)))
    if d[:7] == "2026-05":
        x = dt.date(2026, 5, int(rng.uniform(2, 10))) if r["capture_reference_period"] == "before switch" else dt.date(2026, 5, int(rng.uniform(15, 28)))
    col = BLUE if r["capture_reference_ALT"] == "alt-free" else ORANGE
    a.scatter(x, ratio(r), s=24 if swap else 8, color=col, alpha=1 if swap else .75, lw=.8 if swap else 0, edgecolor=INK if swap else "none", zorder=3)
    if swap: a.annotate(r["code"], (x, ratio(r)), xytext=(6, -3), textcoords="offset points", fontsize=6)
    if r["code"] in ("P013", "P065"): a.annotate(r["code"], (x, ratio(r)), xytext=(4, 3), textcoords="offset points", fontsize=5.5, color=MUTED)
a.set_ylim(-.05, 1.72); a.set_ylabel("single-site CFB ratio"); a.set_xlabel("sequencing month")
a.scatter([], [], color=ORANGE, s=10, label="ALT-bearing capture reference (hs38DH, hs38DH_muc1)"); a.scatter([], [], color=BLUE, s=10, label="alt-free capture reference (GIAB v3; GRCh38 no-ALT for two)")
a.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(0, .87))
bins = np.linspace(0, 1.72, 36)
h.hist([ratio(r) for r in P if r["capture_reference_ALT"] == "ALT-bearing"], bins=bins, orientation="horizontal", color=ORANGE, alpha=.85)
h.hist([ratio(r) for r in P if r["capture_reference_ALT"] == "alt-free"], bins=bins, orientation="horizontal", color=BLUE, alpha=.85)
h.tick_params(labelleft=False); h.set_xlabel("samples"); h.text(.95, .98, "all %d" % len(P), transform=h.transAxes, ha="right", va="top", fontsize=6.3, color=MUTED)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OUT, "Figure3." + ext), dpi=300, bbox_inches="tight")
print("Fig2 dated n=%d, all n=%d" % (n, len(P)))
