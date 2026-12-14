#!/usr/bin/env python3
"""Graphical abstract (5:2). Numbers are those of the manuscript (Figure 3, Supplementary Table S3).
Usage: graphical_abstract.py <out dir>"""
import os, sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
OUT = sys.argv[1]
ORANGE, BLUE, INK, MUTED, GREY = "#D1651A", "#1F6FEB", "#1a1a1a", "#6b6b6b", "#c9c9c9"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
fig = plt.figure(figsize=(200 / 25.4, 80 / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")
ax.text(50, 37.2, "No alt, no patch: the capture reference decides which MHC molecules are sequenced",
        ha="center", va="center", fontsize=10, fontweight="bold", color=INK)
def lane(y, col, ref, fate, keep, ratio, rej):
    ax.add_patch(FancyBboxPatch((1.5, y - 7.2), 97, 14.4, boxstyle="round,pad=0.2,rounding_size=1.2", fc="white", ec=col, lw=1.3))
    ax.text(3.5, y + 4.6, ref, fontsize=8.5, fontweight="bold", color=col, va="center")
    # read prefix in the pore
    ax.plot([4, 16], [y - 0.5, y - 0.5], color=INK, lw=2.4, solid_capstyle="round")
    ax.text(10, y - 3.2, "MHC read prefix\n(first ~400 bases)", ha="center", va="top", fontsize=6.5, color=MUTED)
    ax.add_patch(FancyArrowPatch((17.5, y - 0.5), (29, y - 0.5), arrowstyle="-|>", mutation_scale=9, color=INK, lw=1))
    ax.text(23.2, y + 0.7, "real-time\nalignment", ha="center", va="bottom", fontsize=6.3, color=MUTED)
    ax.text(30, y - 0.5, fate, fontsize=7.2, va="center", color=INK)
    ax.add_patch(FancyArrowPatch((53.5, y - 0.5), (60.5, y - 0.5), arrowstyle="-|>", mutation_scale=9, color=INK, lw=1))
    ax.text(62, y - 0.5, keep, fontsize=7.2, va="center", color=col, fontweight="bold")
    # coverage bar: CFB relative to the panel
    x0, w = 79, 17
    ax.add_patch(plt.Rectangle((x0, y - 4.6), w, 2.2, fc=GREY, ec="none")); ax.add_patch(plt.Rectangle((x0, y - 4.6), w * min(ratio, 1), 2.2, fc=col, ec="none"))
    ax.text(x0 + w / 2, y - 1.6, "CFB depth / panel: %.2f" % ratio, ha="center", va="bottom", fontsize=7, color=INK)
    ax.text(x0 + w / 2, y + 2.2, rej, ha="center", va="bottom", fontsize=6.5, color=MUTED)
lane(26.5, ORANGE, "ALT-bearing capture reference (hs38DH, 7 MHC alternate haplotypes)",
     "primary alignment on an ALT contig,\noutside the primary-only target BED", "ejected: short reads,\nhole at CFB and C2", 0.20, "MinKNOW: 73% of CFB reads rejected")
lane(9.5, BLUE, "Alt-free capture reference (GRCh38 primary assembly)",
     "primary alignment on chr6,\ninside the target BED", "kept: sequenced\nto full length", 0.97, "MinKNOW: 1% of CFB reads rejected")
ax.text(50, 0.9, "At CFB R32Q the risk allele is the reference base: a missing call reads as genetic risk. "
        "The same loss is predicted for GRC patches (ADAMTS13, CFH–CFHR).", ha="center", va="center", fontsize=6.6, color=MUTED, style="italic")
for ext in ("pdf", "png"): fig.savefig(os.path.join(OUT, "Graphical_abstract." + ext), dpi=300)
