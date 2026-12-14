#!/usr/bin/env python3
"""Rebuild every cohort-level number of the paper from the two coded additional files.

Reads  Additional_file_2_sample_index.tsv  (one coded row per library)
       Additional_file_5_read_length_by_locus.tsv
Writes table1.tsv, table2.tsv, allele_frequency.tsv, Additional_file_1.csv, and prints the
run-date agreement, the Fig. 1 and Fig. 5b group values. No sequence data, no identifier."""
import csv, math, os, statistics as st
from collections import defaultdict
import sys
D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
O = sys.argv[2] if len(sys.argv) > 2 else D   # output dir
os.makedirs(O, exist_ok=True)
import glob as _glob
def _f(D, name):
    """The coded file under its Genome Medicine name (Additional_file_N_*) or its NAR name (Supplementary_Data_N_*)."""
    hit = _glob.glob(os.path.join(D, name)) or _glob.glob(os.path.join(D, name.replace("Additional_file_", "Supplementary_Data_")))
    if not hit: raise SystemExit("%s not found in %s" % (name, D))
    return hit[0]
SWITCH_DATE = "2026-05-12"
rows = list(csv.DictReader(open(_f(D, "Additional_file_2_sample_index.tsv")), delimiter="\t"))
AS = [r for r in rows if r["arm"] == "AS" and r["excluded_from_analysis"] in ("", "no")]
WGS = [r for r in rows if r["arm"] == "WGS"]
f = lambda v: float(v) if v not in ("", None, "NA", "not measured", "not recorded") else None

def fisher_one_sided(a, b, c, d):
    n = a + b + c + d; lg = lambda k: math.lgamma(k + 1)
    pr = lambda a, b, c, d: math.exp(lg(a+b)+lg(c+d)+lg(a+c)+lg(b+d)-lg(n)-lg(a)-lg(b)-lg(c)-lg(d))
    p0, tot = pr(a, b, c, d), 0.0
    for i in range(min(a+b, a+c) + 1):
        bb, cc, dd = a+b-i, a+c-i, d-(a-i)
        if min(bb, cc, dd) >= 0 and pr(i, bb, cc, dd) <= p0 * (1 + 1e-9): tot += pr(i, bb, cc, dd)
    return tot

def q(v):
    s = sorted(v)
    pc = lambda p: (lambda k: s[int(k)] + (k - int(k)) * (s[min(int(k)+1, len(s)-1)] - s[int(k)]))(p * (len(s) - 1))
    return "%.2f (%.2f-%.2f)" % (pc(.5), pc(.25), pc(.75))

# Table 1
with open(os.path.join(O, "table1.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Cohort", "n", "median CFB R32 DP", "% DP<10", "% DP<5", "median non-MHC panel DP", "median CFB R32 / panel DP"])
    for lbl, g in (("AS", AS), ("WGS", WGS)):
        d = [f(r["CFB_R32_DP"]) for r in g]; idx = [f(r["depletion_index"]) for r in g if r["depletion_index"]]
        w.writerow([lbl, len(g), "%.0f" % st.median(d), "%.1f%%" % (100*sum(x < 10 for x in d)/len(d)),
                    "%.1f%%" % (100*sum(x < 5 for x in d)/len(d)), "%.0f" % st.median(f(r["median_control_DP"]) for r in g),
                    "%.1f%%" % (100*st.median(idx))])
a = sum(f(r["CFB_R32_DP"]) < 10 for r in AS); c = sum(f(r["CFB_R32_DP"]) < 10 for r in WGS)
print("Table 1 written; DP<10: %d/%d vs %d/%d, Fisher p = %.1e" % (a, len(AS), c, len(WGS), fisher_one_sided(a, len(AS)-a, c, len(WGS)-c)))

# allele frequency (DP >= 5) and Additional file 1
with open(os.path.join(O, "allele_frequency.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["arm", "n_callable", "n_alleles", "n_Q_alleles", "Q_allele_freq", "carriers", "carrier_freq"])
    for lbl, g in (("AS", AS), ("WGS", WGS)):
        c_ = [r["CFB_R32Q_genotype"] for r in g if r["CFB_R32Q_genotype"] and f(r["CFB_R32_DP"]) >= 5]
        nq = sum(x.count("1") for x in c_); car = sum("1" in x for x in c_)
        w.writerow([lbl, len(c_), 2*len(c_), nq, "%.1f%%" % (100*nq/(2*len(c_))), car, "%.1f%%" % (100*car/len(c_))])
with open(os.path.join(O, "Additional_file_1.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["Depth threshold at CFB R32Q (chr6:31,946,403, hg38)",
                "Adaptive-sampling cohort (n = %d)" % len(AS), "Whole-genome controls (n = %d)" % len(WGS)])
    pc = lambda n, N: ("%d (%.1f%%)" % (n, 100 * n / N)) if n < N else "%d (100%%)" % n
    for t in (1, 5, 10, 20):
        na = sum(f(r["CFB_R32_DP"]) >= t for r in AS); nw = sum(f(r["CFB_R32_DP"]) >= t for r in WGS)
        w.writerow(["Depth >= %d" % t, pc(na, len(AS)), pc(nw, len(WGS))])
print("allele_frequency.tsv and Additional_file_1.csv written")

# Fig. 1 and the run-date classification
G = defaultdict(list)
for r in AS:
    if r["capture_reference_ALT"] in ("ALT-bearing", "alt-free") and r["depletion_index"]:
        G[r["capture_reference_ALT"]].append(f(r["depletion_index"]))
print("Fig. 1: CFB median DP %.0f, panel %.0f; ALT n=%d median %.2f | alt-free n=%d median %.2f | %.0f%% below 0.5"
      % (st.median(f(r["CFB_R32_DP"]) for r in AS), st.median(f(r["median_control_DP"]) for r in AS),
         len(G["ALT-bearing"]), st.median(G["ALT-bearing"]), len(G["alt-free"]), st.median(G["alt-free"]),
         100*sum(x < .5 for x in G["ALT-bearing"]+G["alt-free"])/len(G["ALT-bearing"]+G["alt-free"])))
# dates are month-level in the public file, so the switch side is read from capture_reference_period
dt = [("9999" if r["capture_reference_period"] == "after switch" else "0000", f(r["depletion_index"]))
      for r in AS if r["date_source"] == "CRAM @RG DT" and r["depletion_index"]]
SWITCH_DATE = "5000"
a = sum(d >= SWITCH_DATE and i >= .5 for d, i in dt); b = sum(d >= SWITCH_DATE and i < .5 for d, i in dt)
c = sum(d < SWITCH_DATE and i >= .5 for d, i in dt); d_ = sum(d < SWITCH_DATE and i < .5 for d, i in dt)
print("Run date: n=%d with DT; on/after n=%d median %.2f; before n=%d median %.2f; agreement %d/%d; p = %.1e"
      % (len(dt), a+b, st.median(i for d, i in dt if d >= SWITCH_DATE), c+d_, st.median(i for d, i in dt if d < SWITCH_DATE),
         a+d_, len(dt), fisher_one_sided(a, b, c, d_)))

# Table 2
cells = [("A. ALT-bearing capture BED, ALT-bearing capture reference", lambda r: r["capture_bed_ALT"] == "ALT-bearing" and r["capture_reference_ALT"] == "ALT-bearing"),
         ("B. ALT-free capture BED, ALT-bearing capture reference", lambda r: r["capture_bed_ALT"] == "alt-free" and r["capture_reference_ALT"] == "ALT-bearing"),
         ("C. Alt-free capture reference", lambda r: r["capture_reference_ALT"] == "alt-free")]
groups = [(n, [r for r in AS if sel(r)]) for n, sel in cells]
norm = lambda g, k: [f(r[k]) / f(r["fold_C3_CD46"]) for r in g if f(r[k]) is not None and f(r["fold_C3_CD46"])]
share = lambda g, a, b: [f(r[a]) / ((f(r[a]) + f(r[b])) / 2) for r in g if f(r[a]) is not None and f(r[b]) is not None and f(r[a]) + f(r[b]) > 0]
T2 = [("Complement genes in the MHC class III region", None), ("CFB", lambda g: q(norm(g, "fold_CFB"))), ("C2", lambda g: q(norm(g, "fold_C2"))),
      ("HLA genes on the same capture panel", None), ("HLA class I (median of HLA-A, -B, -C)", lambda g: q(norm(g, "fold_HLA_classI"))),
      ("HLA class II (median of 9 loci)", lambda g: q(norm(g, "fold_HLA_classII"))),
      ("Complement genes outside the MHC (reference set)", None), ("C3 (chr19)", lambda g: q(share(g, "mean_depth_C3", "mean_depth_CD46"))),
      ("CD46 (chr1)", lambda g: q(share(g, "mean_depth_CD46", "mean_depth_C3"))),
      ("Panel enrichment of the non-MHC reference set (fold over off-target background)",
       lambda g: q([f(r["fold_C3_CD46"]) for r in g if f(r["fold_C3_CD46"]) and r["bam_prefiltered_to_target"] != "yes"])),
      ("MHC-depletion index (MHC loci / non-MHC complement reference set)",
       lambda g: "%.2f" % st.median(f(r["MHC_index_mean_depth"]) for r in g if r["MHC_index_mean_depth"]))]
with open(os.path.join(O, "table2.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["Locus"] + ["%s (n=%d)" % (n, len(g)) for n, g in groups])
    for lbl, fn in T2: w.writerow([lbl] + (["", "", ""] if fn is None else [fn(g) for _, g in groups]))
print("Table 2 written: cells n =", [len(g) for _, g in groups])

# Fig. 5b from Additional file 5
rl = defaultdict(dict)
for r in csv.DictReader(open(_f(D, "Additional_file_5_read_length_by_locus.tsv")), delimiter="\t"):
    rl[r["code"]][r["locus"]] = r
code = {r["code"]: r for r in AS}
for grp in ("ALT-bearing", "alt-free"):
    v = [f(rl[c]["CFB"]["median_read_length_bp"]) / f(rl[c]["CD46"]["median_read_length_bp"])
         for c in code if code[c]["capture_reference_ALT"] == grp and "CFB" in rl.get(c, {}) and f(rl[c]["CD46"]["median_read_length_bp"])]
    print("Fig. 5b-like, CFB gene only (Fig. 5b itself uses the 65 kb C2-CFB window): %-12s n=%d median ratio CFB/CD46 = %.2f" % (grp, len(v), st.median(v)))
