#!/usr/bin/env python3
"""samples.tsv (code, group, bed_has_alt, cram) from the cohort manifest. Stays on the cluster: it holds internal paths.
D = adaptive sampling, capture reference with ALT contigs; N = adaptive sampling, alt-free capture reference; W = whole genome."""
import csv, os, re, sys
man, out = sys.argv[1:3]
rows = [r for r in csv.DictReader(open(man), delimiter="\t") if r.get("sample")]
S = re.compile(r"\.(on|off)target\b"); names = {r["sample"] for r in rows}
rows = [r for r in rows if not (S.search(r["sample"]) and S.sub("", r["sample"]) in names)]
n = {"D": 0, "N": 0, "W": 0}
with open(out, "w") as o, open(out.replace(".tsv", "_key.tsv"), "w") as k:
    for r in rows:
        if r["arm"] == "WGS": g = "W"
        elif r["arm"] == "AS" and r.get("enriched") == "yes" and r.get("ref_has_alt") in ("yes", "no"): g = "D" if r["ref_has_alt"] == "yes" else "N"
        else: continue
        c = r.get("cram") or ""
        if not c or not os.path.exists(c): continue
        n[g] += 1; code = f"{g}{n[g]:03d}"
        o.write(f"{code}\t{g}\t{r.get('bed_has_alt') or 'NA'}\t{c}\n"); k.write(f"{code}\t{r['sample']}\n")
print("samples:", n)
