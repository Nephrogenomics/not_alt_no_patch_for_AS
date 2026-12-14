#!/usr/bin/env python3
"""Supplementary Figure S2: why five libraries were not enriched, from their MinKNOW run logs.
(a) panel enrichment against the fraction of reads sequenced to their end (sequencing summary end_reason signal_positive);
(b) panel enrichment against the fraction of unblock decisions taken after 2,000 bases had been read (adaptive-sampling log).
18 libraries: the five excluded (enrichment below 3-fold) and the 13 enriched libraries of the same panels and period whose logs
were retained. Input: data/tableS5_run_logs.tsv (coded, one row per library; runs of a library pooled, see Table S5).
Usage: figS2_run_logs.py <out dir>"""
import csv, os, sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "tableS5_run_logs.tsv")
R = list(csv.DictReader(open(DATA), delimiter="\t"))
RED = "#B3261E"; SLATE = "#5B6B7F"; INK = "#1a1a1a"; MUTED = "#6b6b6b"; GREY = "#c8c8c8"
y = [float(r["panel_enrichment_fold"]) for r in R]
X = {"a": ([float(r["pct_reads_sequenced_to_end"]) for r in R], "reads sequenced to their end (%)",
           "a   reads sequenced to their end"),
     "b": ([float(r["pct_unblocks_after_2kb_mean"]) for r in R], "unblock decisions taken after 2 kb (%)",
           "b   late rejection decisions")}
LABEL = {"P024", "P029", "P030", "P046", "P047", "P025", "P026", "P027"}
# label offsets (points) where the default would collide
OFF = {("a", "P047"): (-3, -9, "right"), ("a", "P029"): (-4, 3, "right"), ("b", "P029"): (-3, 5, "right"), ("b", "P046"): (3, -9, "left")}
fig, axes = plt.subplots(1, 2, figsize=(6.69, 2.7), sharey=True)
fig.subplots_adjust(left=.085, right=.985, top=.87, bottom=.19, wspace=.12)
for ax, key in zip(axes, "ab"):
    x, xl, title = X[key]
    ax.axhline(3, color=GREY, ls="--", lw=.9)
    for xi, yi, r in zip(x, y, R):
        exc = r["group"] == "excluded"
        ax.scatter(xi, yi, s=22, marker="o", facecolor=RED if exc else "white", edgecolor=RED if exc else SLATE, lw=1.0, zorder=3)
        if r["code"] in LABEL:
            dx, dy, ha = OFF.get((key, r["code"]), (4, 2, "left"))
            ax.annotate(r["code"], (xi, yi), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=5.4, color=INK if exc else MUTED)
    rho, p = spearmanr(x, y)
    ax.text(.97, .96, "Spearman ρ = %s\np = %s" % (("%.2f" % rho).replace("-", "−"), ("%.0e" % p).replace("e-0", " × 10⁻").replace("e-", " × 10⁻")),
            transform=ax.transAxes, ha="right", va="top", fontsize=5.8, color=MUTED)
    ax.set_xlabel(xl, fontsize=6.2, color=MUTED); ax.tick_params(labelsize=5.8, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GREY)
    ax.set_title(title, fontsize=7.4, loc="left", pad=4, fontweight="bold", color=INK)
    print(key, "rho=%.3f p=%.2e" % (rho, p))
axes[1].set_xlim(-0.2, 4.4)
axes[0].set_ylabel("panel enrichment (fold)", fontsize=6.2, color=MUTED); axes[0].set_ylim(0, 12)
axes[0].text(axes[0].get_xlim()[0] + 0.5, 3.15, "3-fold exclusion threshold", ha="left", va="bottom", fontsize=5.4, color=MUTED)
from matplotlib.lines import Line2D
axes[1].legend(handles=[Line2D([], [], marker="o", ls="", markerfacecolor=RED, markeredgecolor=RED, ms=4.5, label="excluded (n = 5)"),
                        Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=SLATE, ms=4.5, label="enriched, same panels and period (n = 13)")],
               fontsize=5.6, frameon=False, loc="center right")
for ext in ("png", "pdf"): fig.savefig(os.path.join(OUT, "FigureS2." + ext), dpi=600 if ext == "png" else None)
