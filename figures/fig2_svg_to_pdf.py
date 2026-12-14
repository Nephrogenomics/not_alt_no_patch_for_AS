# Figure 2 as a vector PDF from IGV's SVG snapshot (2026-12-10): text no longer clipped by IGV's panel clip paths, track
# names shortened (the IGV name panel cut "Coverage" in two). Alignments and depth unchanged. Needs rsvg-convert.
# Usage: fig2_svg_to_pdf.py <Figure2_IGV_P049.svg> <out.svg> <out.pdf>
import re, sys, subprocess
s = open(sys.argv[1]).read()
def fix(m):
    t = m.group(0); t = re.sub(r'\s+clip-path="url\(#clipPath\d+\)"', '', t, count=1)
    body = m.group(1)
    new = {"P049_depleted_sample.bam Coverag": "P049 coverage", "e": "", "P049_depleted_sample.bam": "P049 reads", "Refseq All": "RefSeq genes"}.get(body)
    return t if new is None else t.replace(">" + body + "</text", ">" + new + "</text")
s2, n = re.subn(r'<text\b(?:(?!>).)*>((?:(?!</text).)*)</text', fix, s, flags=re.S)
assert n == 20, n
for k in ("P049 coverage", "P049 reads", "RefSeq genes"): assert k in s2, k
open(sys.argv[2], "w").write(s2)
subprocess.run(["rsvg-convert", "-f", "pdf", "-z", "0.2625", "-o", sys.argv[3], sys.argv[2]], check=True)   # 2560 px -> 504 pt (7 in) wide
print("ok", n)
