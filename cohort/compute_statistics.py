#!/usr/bin/env python3
"""Statistics added in V20, computed from the coded Additional file 2 alone (no private table, no sequence data).

Usage: compute_statistics.py <dir containing Additional_file_2_sample_index.tsv>
Prints: the Fig. 1 observation (samples captured before the capture-reference change vs whole-genome controls),
the Fig. 3 values (ratio by capture reference), the Table 2 A-vs-B test, and Table S2 (documented provenance only)."""
import csv, os, sys, random, statistics as st
from scipy.stats import mannwhitneyu
D = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
import glob as _glob
def _f(D, name):
    """The coded file under its Genome Medicine name (Additional_file_N_*) or its NAR name (Supplementary_Data_N_*)."""
    hit = _glob.glob(os.path.join(D, name)) or _glob.glob(os.path.join(D, name.replace("Additional_file_", "Supplementary_Data_")))
    if not hit: raise SystemExit("%s not found in %s" % (name, D))
    return hit[0]
rows = list(csv.DictReader(open(_f(D, "Additional_file_2_sample_index.tsv")), delimiter="\t"))
f = lambda v: float(v) if v not in ("", None, "NA", "not measured", "not recorded") else None
AS = [r for r in rows if r["arm"] == "AS" and r["excluded_from_analysis"] in ("", "no")]
WGS = [r for r in rows if r["arm"] == "WGS"]
ratio = lambda r: f(r["CFB_R32_DP"]) / f(r["median_control_DP"])
c2 = lambda r: f(r["C2_single_site_DP"]) / f(r["median_control_DP"])
med = lambda v: (lambda v: "%.2f" % st.median(v) if v else "NA")(list(v))
def q(v):
    s = sorted(v); pc = lambda p: (lambda k: s[int(k)] + (k - int(k)) * (s[min(int(k)+1, len(s)-1)] - s[int(k)]))(p * (len(s) - 1))
    return "%.2f (%.2f-%.2f)" % (pc(.5), pc(.25), pc(.75))
def boot(x, y, n=10000, seed=1):
    rnd = random.Random(seed); d = sorted(st.median([rnd.choice(x) for _ in x]) - st.median([rnd.choice(y) for _ in y]) for _ in range(n))
    return st.median(x) - st.median(y), d[int(.025*n)], d[int(.975*n)]
# ---- Fig. 1: before the change vs whole-genome controls
pre = [r for r in AS if r["capture_reference_period"] != "after switch"]
print("Fig 1  before the change n=%d (all ALT-bearing: %s); WGS n=%d" % (len(pre), all(r["capture_reference_ALT"] == "ALT-bearing" for r in pre), len(WGS)))
for lab, g in (("AS before", pre), ("WGS", WGS)):
    v = [ratio(r) for r in g]
    print("  %-9s CFB DP %.1f  panel DP %.1f  ratio %s  C2 ratio %s  <0.5: %d/%d (%.0f%%)  DP<10: %d" % (lab, st.median(f(r["CFB_R32_DP"]) for r in g),
          st.median(f(r["median_control_DP"]) for r in g), q(v), med(c2(r) for r in g if f(r["C2_single_site_DP"]) is not None),
          sum(x < .5 for x in v), len(v), 100 * sum(x < .5 for x in v) / len(v), sum(f(r["CFB_R32_DP"]) < 10 for r in g)))
print("  Mann-Whitney ratio AS-before vs WGS p=%.1e" % mannwhitneyu([ratio(r) for r in pre], [ratio(r) for r in WGS], alternative="two-sided").pvalue)
# ---- Fig. 3: by capture reference
alt = [r for r in AS if r["capture_reference_ALT"] == "ALT-bearing"]; free = [r for r in AS if r["capture_reference_ALT"] == "alt-free"]
print("Fig 3  ALT-bearing n=%d ratio %s | alt-free n=%d ratio %s | WGS %s | Mann-Whitney p=%.1e | dated %d" % (len(alt), q([ratio(r) for r in alt]), len(free),
      q([ratio(r) for r in free]), q([ratio(r) for r in WGS]), mannwhitneyu([ratio(r) for r in alt], [ratio(r) for r in free], alternative="two-sided").pvalue,
      sum(r["sequencing_date"][:4].isdigit() for r in AS)))
print("  C2 ratio ALT-bearing %s  alt-free %s" % (med(c2(r) for r in alt if f(r["C2_single_site_DP"]) is not None), med(c2(r) for r in free if f(r["C2_single_site_DP"]) is not None)))
# ---- Table 2 cells and A-vs-B test
def cells(g):
    return ([r for r in g if r["capture_bed_ALT"] == "ALT-bearing" and r["capture_reference_ALT"] == "ALT-bearing"],
            [r for r in g if r["capture_bed_ALT"] == "alt-free" and r["capture_reference_ALT"] == "ALT-bearing"],
            [r for r in g if r["capture_reference_ALT"] == "alt-free"])
A, B, C = cells(AS)
xa = [f(r["MHC_index_mean_depth"]) for r in A if f(r["MHC_index_mean_depth"]) is not None]; xb = [f(r["MHC_index_mean_depth"]) for r in B if f(r["MHC_index_mean_depth"]) is not None]
d, lo, hi = boot(xb, xa)
print("Table 2  n A/B/C = %d/%d/%d, assigned %d of %d; index A %.3f B %.3f; B-A %.3f (bootstrap 95%% CI %.3f to %.3f); Mann-Whitney p=%.3f" % (
      len(A), len(B), len(C), len(A) + len(B) + len(C), len(AS), st.median(xa), st.median(xb), d, lo, hi, mannwhitneyu(xa, xb, alternative="two-sided").pvalue))
# ---- Table S2: documented provenance only
doc = [r for r in AS if r["capture_provenance"].startswith("documented")]
Ad, Bd, Cd = cells(doc)
norm = lambda g, k: [f(r[k]) / f(r["fold_C3_CD46"]) for r in g if f(r[k]) is not None and f(r["fold_C3_CD46"])]
share = lambda g, a, b: [f(r[a]) / ((f(r[a]) + f(r[b])) / 2) for r in g if f(r[a]) is not None and f(r[b]) is not None and f(r[a]) + f(r[b]) > 0]
enr = lambda g: [f(r["fold_C3_CD46"]) for r in g if f(r["fold_C3_CD46"]) and r["bam_prefiltered_to_target"] != "yes"]
S4 = [("CFB", lambda g: q(norm(g, "fold_CFB"))), ("C2", lambda g: q(norm(g, "fold_C2"))), ("HLA class I", lambda g: q(norm(g, "fold_HLA_classI"))),
      ("HLA class II", lambda g: q(norm(g, "fold_HLA_classII"))), ("C3", lambda g: q(share(g, "mean_depth_C3", "mean_depth_CD46"))),
      ("CD46", lambda g: q(share(g, "mean_depth_CD46", "mean_depth_C3"))), ("Enrichment", lambda g: q(enr(g))),
      ("MHC-wide index", lambda g: "%.2f" % st.median(f(r["MHC_index_mean_depth"]) for r in g if f(r["MHC_index_mean_depth"]) is not None))]
print("Table S2  documented n=%d; cells %d/%d/%d; enrichment n %d/%d/%d" % (len(doc), len(Ad), len(Bd), len(Cd), len(enr(Ad)), len(enr(Bd)), len(enr(Cd))))
for lab, fn in S4: print("  %-15s %s | %s | %s" % (lab, fn(Ad), fn(Bd), fn(Cd)))
# ---- the other statistics of the text, from the same file
import math
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
dp = lambda r: f(r["CFB_R32_DP"])
below = lambda g: sum(dp(r) < 10 for r in g)
print("Fisher DP<10: %d/%d vs %d/%d p=%%.1e | ALT %d/%d vs WGS p=%%.1e | ALT vs alt-free %d/%d p=%%.1e" % (below(AS), len(AS), below(WGS), len(WGS), below(alt), len(alt), below(free), len(free)) % (
      fisher_exact([[below(AS), len(AS) - below(AS)], [below(WGS), len(WGS) - below(WGS)]])[1],
      fisher_exact([[below(alt), len(alt) - below(alt)], [below(WGS), len(WGS) - below(WGS)]])[1],
      fisher_exact([[below(alt), len(alt) - below(alt)], [below(free), len(free) - below(free)]])[1]))
def alleles(g, missing_as_ref=False):
    # DP >= 5: callable comparison. missing_as_ref: below the DP-10 calling floor the genotype is scored 0/0 (homozygous risk)
    q_ = n = 0; floor = 10 if missing_as_ref else 5
    for r in g:
        gt = r["CFB_R32Q_genotype"]
        if dp(r) is not None and dp(r) >= floor and gt: q_ += gt.count("1"); n += 2
        elif missing_as_ref: n += 2
    return q_, n
for lab, mar in (("DP>=5", False), ("missing as REF", True)):
    qa, na = alleles(AS, mar); qw, nw = alleles(WGS)
    res = odds_ratio([[qa, na - qa], [qw, nw - qw]]); ci = res.confidence_interval()
    print("Allele Q %-15s AS %.1f%% of %d  WGS %.1f%% of %d  OR %.2f (%.2f-%.2f) Fisher p=%.2f" % (lab, 100*qa/na, na, 100*qw/nw, nw, res.statistic, ci.low, ci.high,
          fisher_exact([[qa, na - qa], [qw, nw - qw]])[1]))
SW = "2026-05-12"; dt_ = [r for r in AS if r["date_source"].startswith("CRAM")]
a_ = sum(r["sequencing_date"] >= SW[:7] and r["capture_reference_period"] == "after switch" and ratio(r) >= .5 for r in dt_)
print("Run date (CRAM DT) n=%d" % len(dt_))
tab = [[sum(r["capture_reference_period"] == "after switch" and ratio(r) >= .5 for r in dt_), sum(r["capture_reference_period"] == "after switch" and ratio(r) < .5 for r in dt_)],
       [sum(r["capture_reference_period"] == "before switch" and ratio(r) >= .5 for r in dt_), sum(r["capture_reference_period"] == "before switch" and ratio(r) < .5 for r in dt_)]]
(a, b), (c, d) = tab; orr = a * d / (b * c); se = math.sqrt(1/a + 1/b + 1/c + 1/d)
print("  table %s agree %d/%d  sample OR %.0f  Woolf 95%% CI %.0f-%.0f  Fisher p=%.1e" % (tab, a + d, a + b + c + d, orr, math.exp(math.log(orr) - 1.96*se), math.exp(math.log(orr) + 1.96*se), fisher_exact(tab)[1]))

# Libraries with and without MinKNOW per-read records (added 2026-12-02): the run logs are a retained subset, not a selected one.
# A library has records when Additional file 5 / Supplementary Data 5 gives it a rejected fraction at CFB.
logs = {r["code"] for r in csv.DictReader(open(_f(D, "Additional_file_5_read_length_by_locus.tsv")), delimiter="\t")
        if r["locus"] == "CFB" and r["fraction_rejected_by_adaptive_sampling"] not in ("no run log archived", "not measured", "NA", "")}
for lab, grp in (("ALT-bearing", alt), ("alt-free", free)):
    w = [ratio(r) for r in grp if r["code"] in logs]; wo = [ratio(r) for r in grp if r["code"] not in logs]
    print("Run logs, %-11s with n=%d median %.2f | without n=%d median %.2f | Mann-Whitney p=%.2f"
          % (lab, len(w), st.median(w), len(wo), st.median(wo), mannwhitneyu(w, wo, alternative="two-sided").pvalue))

# Added 2026-12-10 (co-author review). MinKNOW release strata: within each release in use in 2025-2026, the capture
# reference separates depleted from non-depleted samples.
for rel in ("25.09.16", "26.01.15"):
    cells = []
    for lab, grp in (("ALT-bearing", alt), ("alt-free", free)):
        v = [ratio(r) for r in grp if r["minknow_release"] == rel]
        cells.append("%s n=%d median %.2f" % (lab, len(v), st.median(v)))
    print("Release %s: %s" % (rel, " | ".join(cells)))
# CFB R32Q Q allele: the gVCF call whatever the depth (Additional file 2) against the pipeline rule that scores a sample
# below 10 reads as 0/0; and in the controls, by 1000 Genomes superpopulation.
nq = lambda g: {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}[g]
raw = sum(nq(r["CFB_R32Q_genotype"]) for r in AS); fill = sum(0 if dp(r) < 10 else nq(r["CFB_R32Q_genotype"]) for r in AS)
low = [r for r in AS if dp(r) < 10]
print("Q allele, adaptive sampling: gVCF call %d/%d (%.1f%%); below 10 reads scored 0/0 %d/%d (%.1f%%); %d of the %d below 10 reads called 0/1 or 1/1"
      % (raw, 2 * len(AS), 100 * raw / (2 * len(AS)), fill, 2 * len(AS), 100 * fill / (2 * len(AS)), sum(nq(r["CFB_R32Q_genotype"]) > 0 for r in low), len(low)))
if "superpopulation_1000G" in WGS[0]:
    for sp_ in ("AFR", "EAS", "EUR", "SAS", "NA"):
        g = [r for r in WGS if r["superpopulation_1000G"] == sp_]
        q_ = sum(nq(r["CFB_R32Q_genotype"]) for r in g)
        print("Q allele, controls %-3s n=%3d  %d/%d (%.1f%%)" % (sp_ if sp_ != "NA" else "non-1000G", len(g), q_, 2 * len(g), 100 * q_ / (2 * len(g))))
