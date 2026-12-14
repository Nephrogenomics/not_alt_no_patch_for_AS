#!/usr/bin/env python3
"""Supplementary Figure S1 (Supplementary Data 3): cohort flow of the clinical adaptive-sampling series.

Reads Supplementary Data 2 only. 136 coded libraries -> 2 whole-genome runs set aside -> 5 libraries
excluded for panel enrichment < 3-fold -> 129 analysed -> 105 ALT-bearing / 24 alt-free capture
reference, with the ALT content of their capture BED (the columns of Table 2).
Fails if any text overflows its box.
"""
import csv, os, sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

import glob
# Usage: figS1_cohort_flow.py <supplementary data dir> <out dir>
D, OUT = sys.argv[1], sys.argv[2]
SD = "Additional file" if (len(sys.argv) > 3 and sys.argv[3] == "gm") else "Supplementary Data"   # journal naming
AF2 = (glob.glob(os.path.join(D, "Supplementary_Data_2_sample_index*")) + glob.glob(os.path.join(D, "Additional_file_2_sample_index*")))[0]
BLUE = "#1F6FEB"; ORANGE = "#D1651A"; INK = "#1a1a1a"; MUTED = "#6b6b6b"; GREY = "#b8b8b8"

rows = [r for r in csv.DictReader(open(AF2), delimiter="\t") if r["code"].startswith("P")]
kept = [r for r in rows if r["excluded_from_analysis"] == "no"]
wgs = [r for r in rows if r["excluded_from_analysis"] == "whole-genome run without adaptive sampling"]
excl = [r for r in rows if r["excluded_from_analysis"] == "panel enrichment below 3-fold over off-target background"]
assert len(wgs) == 2 and len(rows) == len(kept) + len(wgs) + len(excl)
alt = [r for r in kept if r["capture_reference_ALT"] == "ALT-bearing"]
free = [r for r in kept if r["capture_reference_ALT"] == "alt-free"]
bed = lambda G, v: sum(r["capture_bed_ALT"] == v for r in G)
doc = sum(r["capture_provenance"].startswith("documented") for r in kept)
codes = lambda L: ", ".join(r["code"] for r in L)
fold = sorted(float(r["fold_C3_CD46"]) for r in excl)
fw = [float(r["fold_C3_CD46"]) for r in wgs]

fig = plt.figure(figsize=(6.69, 4.1))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 61.3); ax.axis("off")
boxes = []
def box(x, y, w, h, lines, ec=INK, fc="white", fs=7.0):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec, lw=.9, zorder=3)
    ax.add_patch(p); step = h / (len(lines) + 1); ts = []
    for i, t in enumerate(lines):
        ts.append(ax.text(x + w / 2, y + h - step * (i + 1), t, ha="center", va="center", fontsize=fs,
                          fontweight="bold" if i == 0 else "normal", color=INK, zorder=4))
    boxes.append((p, ts))
def arrow(x0, y0, x1, y1, c=INK):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=2,
                arrowprops=dict(arrowstyle="-|>", color=c, lw=.9, shrinkA=0, shrinkB=0, mutation_scale=8))

MX, MW = 3, 44; SX, SW = 55, 42
box(MX, 51, MW, 8.5, ["Clinical adaptive-sampling series", "%d coded libraries (P001 to P140)" % len(rows)])
box(SX, 50.25, SW, 10, ["Set aside: 2 whole-genome runs", "without adaptive sampling", "%s (enrichment %.1f- and %.1f-fold)" % (codes(wgs), fw[0], fw[1])], ec=GREY, fc="#f3f3f3")
arrow(MX + MW, 55.25, SX, 55.25, MUTED); arrow(MX + MW / 2, 51, MX + MW / 2, 44)
box(MX, 35.5, MW, 8.5, ["%d adaptive-sampling libraries" % (len(kept) + len(excl)), "enrichment assessed on the coverage data"])
box(SX, 32.5, SW, 14.5, ["Excluded: %d libraries" % len(excl), "panel enrichment below 3-fold", "over the off-target background", codes(excl[:3]) + ",", codes(excl[3:]) + " (%.1f to %.1f-fold)" % (fold[0], fold[-1])], ec=ORANGE, fc="#fbeee6")
arrow(MX + MW, 39.75, SX, 39.75, ORANGE); arrow(MX + MW / 2, 35.5, MX + MW / 2, 28.5)
box(MX, 18.5, MW, 10, ["%d analysed samples" % len(kept), "Table 1, Figure 3, %s 1" % SD, "provenance: %d documented, %d inferred" % (doc, len(kept) - doc)])
ax.plot([MX + MW / 2, MX + MW / 2], [18.5, 16], color=INK, lw=.9, zorder=2)
ax.plot([17.5, 50], [16, 16], color=INK, lw=.9, zorder=2)
arrow(17.5, 16, 17.5, 13.5); arrow(50, 16, 50, 13.5)
box(1, 1.5, 33, 12, ["ALT-bearing capture reference", "n = %d" % len(alt), "capture BED: ALT-bearing %d, alt-free %d," % (bed(alt, "ALT-bearing"), bed(alt, "alt-free")), "undetermined %d" % bed(alt, "undetermined")], ec=ORANGE)
box(36, 1.5, 28, 12, ["alt-free capture reference", "n = %d" % len(free)] + (["capture BED: alt-free %d," % bed(free, "alt-free"), "undetermined %d" % bed(free, "undetermined")] if bed(free, "undetermined") else ["capture BED: alt-free %d" % bed(free, "alt-free")]), ec=BLUE)
ax.text(67, 7.5, "Table 2 compares the %d and %d\n(columns A and B)" % (bed(alt, "ALT-bearing"), bed(alt, "alt-free")) + " with the %d (column C).\nAll %d libraries keep their row in\n%s 2 (excluded_from_analysis)." % (len(free), len(rows), SD), fontsize=6.4, color=MUTED, va="center", linespacing=1.35)

fig.canvas.draw(); R = fig.canvas.get_renderer()
for p, ts in boxes:
    bb = p.get_window_extent(R)
    for t in ts:
        tb = t.get_window_extent(R)
        assert tb.x0 > bb.x0 + 3 and tb.x1 < bb.x1 - 3 and tb.y0 > bb.y0 and tb.y1 < bb.y1, "overflow: " + t.get_text()
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "FigureS1." + ext), dpi=300 if ext == "png" else None)
print("ALT-bearing BED %d/%d/%d; alt-free BED %d/%d; documented %d" % (bed(alt, "ALT-bearing"), bed(alt, "alt-free"), bed(alt, "undetermined"), bed(free, "alt-free"), bed(free, "undetermined"), doc))
