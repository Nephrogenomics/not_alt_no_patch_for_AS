#!/usr/bin/env python3
"""Figure 5, vector-only, for the reference-swap pair of Figure 4 (P110, P108) and the cohort:
(a) read-length ECDF at the MHC and at CD46 in the two samples, (b) per-sample ratio of median
read length MHC/CD46 across the cohort (Supplementary Data 5, C2-CFB window and CD46 rows).
Usage: fig5_read_length.py <supplementary data dir> <out dir>. Panel a reads data/fig5_read_lengths.tsv (data/fig5_reads.tsv: the same reads with their aligned span)
(aligned span and length of each primary alignment of the two samples; no sequence, no CIGAR)."""
import csv, os, re, sys, statistics as st, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
def supp(D, n, stem):
    """Supplementary Data n, under its submission name or its earlier 'Additional file' name."""
    import glob, os
    for p in (f"Supplementary_Data_{n}_{stem}", f"Additional_file_{n}_{stem}"):
        hit = glob.glob(os.path.join(D, p + "*"))
        if hit: return hit[0]
    raise SystemExit(f"Supplementary Data {n} ({stem}) not found in {D}")
D, OUT = sys.argv[1], sys.argv[2]
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
SAMPLE = {"altfree": "P108", "altref": "P110"}
BLUE = "#1F6FEB"; ORANGE = "#D1651A"; INK = "#1a1a1a"; MUTED = "#6b6b6b"; GREY = "#c8c8c8"
S0, S1 = 31916700, 31951833
def span(cig): return sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cig))
def reads(lbl):
    out = []
    for r in csv.DictReader(open(os.path.join(DATA, "fig5_reads.tsv")), delimiter="\t"):
        if r["sample_code"] != SAMPLE[lbl]: continue
        a, b = int(r["start_hg38"]), int(r["end_hg38"])
        out.append((max(a, S0), min(b, S1), int(r["read_length"])))
    return sorted(out)
def pack(rs, maxrows=140):
    ends = []; segs = []
    for a, b, L in rs:
        for i, e in enumerate(ends):
            if a > e + 60: ends[i] = b; segs.append((a, b, i, L)); break
        else:
            if len(ends) < maxrows: ends.append(b); segs.append((a, b, len(ends) - 1, L))
    return segs, len(ends)
NROW = max(pack(reads(l))[1] for l in ("altfree", "altref"))
_L = list(csv.DictReader(open(os.path.join(DATA, "fig5_read_lengths.tsv")), delimiter="\t"))
lens = {lbl: {loc: np.array([float(r["read_length"]) for r in _L if r["sample_code"] == SAMPLE[lbl] and r["locus"] == loc]) for loc in ("MHC", "CD46")} for lbl in ("altfree", "altref")}
fig = plt.figure(figsize=(6.69, 2.75))
gs = fig.add_gridspec(1, 2, wspace=.32, left=.09, right=.985, top=.88, bottom=.2)
ax = fig.add_subplot(gs[0, 0])
for lbl, col in (("altref", ORANGE), ("altfree", BLUE)):
    for loc, ls in (("MHC", "-"), ("CD46", "--")):
        v = np.sort(lens[lbl][loc]); ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=col, ls=ls, lw=1.3 if ls == "-" else 1.0)
ax.axvline(1000, color=GREY, ls=":", lw=.9); ax.text(1060, .97, "1 kb", fontsize=5.8, color=MUTED, va="top")
ax.set_xscale("log"); ax.set_xlim(200, 6e4); ax.set_ylim(0, 1.02)
ax.set_xlabel("aligned read length (bp, log scale)", fontsize=6.2, color=MUTED); ax.set_ylabel("cumulative fraction of reads", fontsize=6.2, color=MUTED)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=ORANGE, lw=1.3, label="ALT-bearing (P110), MHC"), Line2D([], [], color=ORANGE, lw=1, ls="--", label="ALT-bearing (P110), CD46"),
                   Line2D([], [], color=BLUE, lw=1.3, label="alt-free (P108), MHC"), Line2D([], [], color=BLUE, lw=1, ls="--", label="alt-free (P108), CD46")],
          fontsize=5.3, frameon=False, loc="lower right")
ax.set_title("a   read length, the two samples", fontsize=7.4, loc="left", pad=4, fontweight="bold", color=INK)
R = list(csv.DictReader(open(supp(D, 5, "read_length_by_locus")), delimiter="\t"))
win = {r["code"]: float(r["median_read_length_bp"]) for r in R if r["locus"].startswith("C2-CFB")}
cd = {r["code"]: float(r["median_read_length_bp"]) for r in R if r["locus"] == "CD46"}
grp = {r["code"]: r["group"] for r in R}
ax = fig.add_subplot(gs[0, 1]); res = {}
for i, (g, col) in enumerate((("ALT-bearing capture reference", ORANGE), ("Alt-free capture reference", BLUE))):
    v = [win[c] / cd[c] for c in win if grp[c] == g and c in cd and cd[c] > 0]; res[g] = v
    x = np.random.default_rng(1).normal(i, .06, len(v)); ax.scatter(x, v, s=6, color=col, alpha=.65, linewidths=0, zorder=3)
    ax.plot([i - .25, i + .25], [st.median(v)] * 2, color=INK, lw=1.5, zorder=4)
    ax.text(i, 1.62, "n = %d" % len(v), ha="center", fontsize=6, color=MUTED)
ax.axhline(1, color=GREY, ls=":", lw=.9); ax.set_ylim(0, 1.72); ax.set_xlim(-.6, 1.6)
ax.set_xticks([0, 1]); ax.set_xticklabels(["ALT-bearing\ncapture reference", "alt-free\ncapture reference"], fontsize=6.2)
ax.set_ylabel("median read length, MHC / CD46", fontsize=6.2, color=MUTED)
ax.set_title("b   whole cohort", fontsize=7.4, loc="left", pad=4, fontweight="bold", color=INK)
for a in fig.axes:
    a.tick_params(labelsize=5.8, colors=MUTED, length=2)
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): a.spines[sp].set_color(GREY)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OUT, "Figure5." + ext), dpi=300)
for lbl in ("altref", "altfree"):
    m, c = lens[lbl]["MHC"], lens[lbl]["CD46"]
    print(lbl, "MHC median %.0f, <1kb %.0f%% | CD46 median %.0f, <1kb %.0f%%" % (np.median(m), 100*(m < 1000).mean(), np.median(c), 100*(c < 1000).mean()))
a_, f_ = res["ALT-bearing capture reference"], res["Alt-free capture reference"]
print("cohort ratio ALT %.2f (%.2f-%.2f, n=%d) | alt-free %.2f (%.2f-%.2f, n=%d)" % (st.median(a_), min(a_), max(a_), len(a_), st.median(f_), min(f_), max(f_), len(f_)))
