#!/usr/bin/env python3
"""Figure 2, larger and re-framed, from the vector PDF made by fig2_svg_to_pdf.py (IGV snapshot of P049).

The IGV snapshot gave the depth track 8 points of height, too little to read. This script re-places the tracks of that
PDF, as vector drawings, without touching the alignments: the depth track of each locus is stretched to 60 points, the
reads keep their shape, and titles, a depth axis and track names are drawn anew. IGV's own "[0 - 70]" label, which the
stretch would distort, is covered.
Usage: fig2_relayout.py <Figure2 from fig2_svg_to_pdf.py (.pdf)> <out.pdf>      (needs pypdf and matplotlib)
"""
import io, sys
import matplotlib
matplotlib.use("Agg"); matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, DecodedStreamObject, DictionaryObject, FloatObject, NameObject

src_pdf, out_pdf = sys.argv[1:3]
PX = 0.24                                    # points per pixel of the 300-dpi rendering used to measure the tracks
HS = 215.184375                              # height of the source page, points
SRC_X = {"left": (141 * PX, 1109.5 * PX), "right": (1116.5 * PX, 2100 * PX)}
SRC_Y = {"depth": (110 * PX, 143 * PX), "reads": (143.5 * PX, 843 * PX), "genes": (846.5 * PX, 879 * PX)}
W, H = 504.0, 286.0
DST_X = {"left": (36.0, 265.0), "right": (275.0, 504.0)}
DST_Y = {"depth": (20.0, 80.0), "reads": (84.0, 266.0), "genes": (270.0, 280.0)}
INK, MUTED = "#1a1a1a", "#6b6b6b"

# ---- overlay: titles, depth axis, track names (matplotlib, fonts embedded)
fig = plt.figure(figsize=(W / 72, H / 72)); fig.patch.set_alpha(0)
def T(x, y, s, **k): fig.text(x / W, 1 - y / H, s, **k)
T(DST_X["left"][0], 13, "C2 and CFB", fontsize=8, fontweight="bold", color=INK, fontstyle="italic")
T(DST_X["left"][0] + 58, 13, "chr6:31,916,700-31,951,833 · 254 reads", fontsize=6.5, color=MUTED)
T(DST_X["right"][0], 13, "CD46", fontsize=8, fontweight="bold", color=INK, fontstyle="italic")
T(DST_X["right"][0] + 27, 13, "chr1:207,752,038-207,795,516 · 399 reads", fontsize=6.5, color=MUTED)
y0, y1 = DST_Y["depth"]
for v in (0, 35, 70):
    y = y1 - (y1 - y0) * v / 70
    T(DST_X["left"][0] - 5, y + 2.2, str(v), fontsize=6, color=MUTED, ha="right")
    fig.add_artist(Line2D([(DST_X["left"][0] - 3) / W, DST_X["left"][0] / W], [1 - y / H] * 2, color=MUTED, lw=.5))
T(9, (y0 + y1) / 2, "depth (×)", fontsize=6.5, color=INK, rotation=90, va="center", ha="center")
T(9, sum(DST_Y["reads"]) / 2, "reads (primary alignments)", fontsize=6.5, color=INK, rotation=90, va="center", ha="center")
T(DST_X["left"][0] - 5, DST_Y["genes"][1] - 2, "genes", fontsize=6, color=MUTED, ha="right")
for col in DST_X.values():
    for (a, b) in DST_Y.values():
        fig.add_artist(Line2D([col[0] / W, col[1] / W, col[1] / W, col[0] / W, col[0] / W],
                              [1 - a / H, 1 - a / H, 1 - b / H, 1 - b / H, 1 - a / H], color="#b0b0b0", lw=.5))
buf = io.BytesIO(); fig.savefig(buf, format="pdf", transparent=True); buf.seek(0)

# ---- the tracks of the source page, placed as one form XObject drawn six times (clipped and scaled)
w = PdfWriter(clone_from=PdfReader(buf)); page = w.pages[0]
sp = w.add_page(PdfReader(src_pdf).pages[0])
form = DecodedStreamObject(); form.set_data(sp.get_contents().get_data())
form.update({NameObject("/Type"): NameObject("/XObject"), NameObject("/Subtype"): NameObject("/Form"),
             NameObject("/BBox"): ArrayObject([FloatObject(0), FloatObject(0), FloatObject(504), FloatObject(HS)]),
             NameObject("/Resources"): sp["/Resources"]})
ref = w._add_object(form.flate_encode())
ops = []
for col in ("left", "right"):
    for trk in ("depth", "reads", "genes"):
        (sx0, sx1), (sy0, sy1) = SRC_X[col], SRC_Y[trk]; (dx0, dx1), (dy0, dy1) = DST_X[col], DST_Y[trk]
        a, d = (dx1 - dx0) / (sx1 - sx0), (dy1 - dy0) / (sy1 - sy0)
        e, f = dx0 - a * sx0, (H - dy1) - d * (HS - sy1)
        ops.append(f"q {dx0:.3f} {H - dy1:.3f} {dx1 - dx0:.3f} {dy1 - dy0:.3f} re W n {a:.5f} 0 0 {d:.5f} {e:.3f} {f:.3f} cm /FmSrc Do Q")
        if trk == "depth":                   # cover IGV's own range label (top left of the track)
            ops.append(f"q 0.980 0.980 0.980 rg {dx0:.3f} {H - dy0 - 0.5 - 11 * PX * d:.3f} {36 * PX * a:.3f} {11 * PX * d:.3f} re f Q")
res = page["/Resources"]
if "/XObject" not in res: res[NameObject("/XObject")] = DictionaryObject()
res["/XObject"][NameObject("/FmSrc")] = ref
new = DecodedStreamObject(); new.set_data(("\n".join(ops) + "\n").encode() + page.get_contents().get_data())
page[NameObject("/Contents")] = w._add_object(new.flate_encode())
w.remove_page(1)
with open(out_pdf, "wb") as o: w.write(o)
print("wrote", out_pdf)
