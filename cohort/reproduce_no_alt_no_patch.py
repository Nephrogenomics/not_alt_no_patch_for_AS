#!/usr/bin/env python3
"""
reproduce_no_alt_no_patch.py
Reproduces every number reported in:
  "No alt, no patch: ALT contigs in the capture reference deplete MHC coverage
   under nanopore adaptive sampling"

WHY THIS SCRIPT EXISTS
----------------------
An earlier version of this analysis measured "depth" with pysam's
AlignmentFile.count(), which returns the NUMBER OF READS overlapping a window,
not the sequencing depth. Because the artefact described in this paper truncates
MHC reads to a few hundred bases, a read count overestimates depth exactly where
the artefact bites, and therefore understates the depletion. Every depth in the
manuscript is now read as the DP field of the per-sample gVCF at a single
position per locus, by the same procedure in both cohort arms.

INPUTS
------
A manifest TSV with a header and these columns (extra columns are ignored):

  sample        unique sample identifier
  arm           "AS" (adaptive sampling) or "WGS" (whole-genome control)
  gvcf          path to the per-sample gVCF (bgzipped + indexed)
  cram          path to the aligned CRAM/BAM (needed for --read-length and --table2)
  capture_bed   capture BED file name loaded on the instrument, or "" if unknown
  capture_ref   capture reference file name loaded on the instrument, or ""
  bed_has_alt   "yes" / "no" / "" - whether that BED contains ALT contigs
  ref_has_alt   "yes" / "no" / "" - whether that reference contains ALT contigs
  enriched      "yes" / "no" - whether target enrichment is confirmed in the data

REQUIREMENTS
------------
  bcftools >= 1.15 and samtools >= 1.15 on PATH; python >= 3.9. No pysam.

USAGE
-----
  python3 reproduce_no_alt_no_patch.py --manifest manifest.tsv --outdir results
  python3 reproduce_no_alt_no_patch.py --manifest manifest.tsv --outdir results \
          --read-length --table2 --reference GRCh38_no_alt_analysis_set.fa
"""

import argparse
import re, csv, subprocess, statistics as st, sys, os, collections
from math import comb, log, exp, sqrt

# --- fixed analysis coordinates, hg38 -----------------------------------------
# One position per locus. CFB R32Q is rs641153 itself; the others are the centre
# of the 1 kb window historically used for that locus.
LOCI = {
    "CFB":  ("chr6",  31_946_403),   # MHC class III, rs641153 (R32Q)
    "C2":   ("chr6",  31_900_500),   # MHC class III, second test locus
    "CFH":  ("chr1", 196_716_500),   # non-MHC on-target control
    "CD46": ("chr1", 207_782_500),   # non-MHC on-target control
    "C3":   ("chr19",  6_718_500),   # non-MHC on-target control
    "CFI":  ("chr4", 109_760_500),   # non-MHC on-target control
}
CONTROL_LOCI = ["CFH", "CD46", "C3", "CFI"]
DP_FLOOR = 10
AF_MIN_DP = 5                        # depth required to call the allele frequency
SWITCH_DATE = "2026-05-12"           # first run on the alt-free capture reference

# Regions used for the read-length comparison (whole-gene spans, hg38)
RLEN_REGIONS = {"MHC": "chr6:31890000-31955000", "CD46": "chr1:207752000-207795000"}


WARNINGS = collections.Counter()


def sh(cmd, tolerate=False):
    """Run a shell command. A non-zero exit is reported, never swallowed:
    a silent empty result would be read downstream as 'no coverage', which is
    exactly the kind of error this script exists to avoid."""
    p = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if p.returncode != 0 and not tolerate:
        WARNINGS[p.stderr.strip().split("\n")[0][:120] or f"exit {p.returncode}"] += 1
    return p.stdout


def need(tool):
    if not sh(f"command -v {tool}").strip():
        sys.exit(f"[FATAL] {tool} not found on PATH")


# --- depth -------------------------------------------------------------------
def gvcf_depth(gvcf, chrom, pos, retries=2):
    """DP at one position: the variant record's DP, or the DP of the reference
    block that spans it. Returns (dp, genotype) or (None, None). A failed
    bcftools call is retried, then counted as a warning - never silently
    treated as absence of coverage."""
    for attempt in range(retries + 1):
        p = subprocess.run(f"bcftools view -H -r {chrom}:{pos} {gvcf}",
                           shell=True, capture_output=True, text=True)
        if p.returncode == 0:
            break
        if attempt == retries:
            WARNINGS[f"bcftools failed on {os.path.basename(gvcf)}"] += 1
            return None, None
    line = p.stdout.split("\n")[0]
    if not line.strip():
        return None, None
    f = line.split("\t")
    if len(f) < 10:
        return None, None
    keys, vals = f[8].split(":"), f[9].split(":")
    d = dict(zip(keys, vals))
    dp = int(d["DP"]) if d.get("DP", "").isdigit() else None
    gt = "0/0" if f[4] == "<NON_REF>" else d.get("GT", "./.").replace("|", "/")
    return dp, gt


def collect_depths(rows):
    out = {}
    for i, r in enumerate(rows, 1):
        if i % 25 == 0 or i == len(rows):
            print(f"  depth {i}/{len(rows)}", file=sys.stderr)
        d, g = {}, {}
        for name, (c, p) in LOCI.items():
            d[name], g[name] = gvcf_depth(r["gvcf"], c, p)
        out[r["sample"]] = (d, g)
    print(file=sys.stderr)
    return out


def depletion_index(d):
    ctl = [d[k] for k in CONTROL_LOCI if d.get(k) is not None]
    if len(ctl) < 3 or d.get("CFB") is None:
        return None, None
    m = st.median(ctl)
    # a control median of 0 makes the ratio undefined; a CFB depth of 0 does not.
    return ((d["CFB"] / m) if m > 0 else None), m


# --- statistics --------------------------------------------------------------
def fisher_one_sided(a, b, c, d):
    n1, n2, k, tot = a + b, c + d, a + c, a + b + c + d
    return sum(comb(n1, i) * comb(n2, k - i) for i in range(a, min(n1, k) + 1)) / comb(tot, k)


def odds_ratio(a, b, c, d):
    """Plain OR when every cell is non-empty, Haldane-corrected otherwise.
    Returns (or, lo, hi, corrected)."""
    corr = 0 if min(a, b, c, d) > 0 else 0.5
    A, B, C, D = a + corr, b + corr, c + corr, d + corr
    o = (A * D) / (B * C)
    se = sqrt(1 / A + 1 / B + 1 / C + 1 / D)
    return o, exp(log(o) - 1.96 * se), exp(log(o) + 1.96 * se), bool(corr)


def med_iqr(v):
    v = sorted(v)
    q = st.quantiles(v, n=4)
    return st.median(v), q[0], q[2]


# --- outputs -----------------------------------------------------------------
def table1(rows, dep, out):
    arms = {"AS": [r for r in rows if r["arm"] == "AS" and r.get("enriched") == "yes"],
            "WGS": [r for r in rows if r["arm"] == "WGS"]}
    res = {}
    with open(os.path.join(out, "table1.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Cohort", "n", "median CFB R32 DP", "% DP<10", "% DP<5",
                    "median non-MHC panel DP", "median CFB R32 / panel DP"])
        for arm, rs in arms.items():
            cfb = [dep[r["sample"]][0]["CFB"] for r in rs if dep[r["sample"]][0].get("CFB") is not None]
            pan = [depletion_index(dep[r["sample"]][0])[1] for r in rs]
            pan = [p for p in pan if p is not None and p > 0]
            # `is not None`, not a truth test: a ratio of exactly 0 is the most
            # depleted observation there is, not a missing value.
            rat = [i for i, _ in (depletion_index(dep[r["sample"]][0]) for r in rs)
                   if i is not None]
            res[arm] = dict(n=len(cfb), below10=sum(1 for x in cfb if x < DP_FLOOR))
            w.writerow([arm, len(cfb), round(st.median(cfb)),
                        f"{100*sum(1 for x in cfb if x < 10)/len(cfb):.1f}%",
                        f"{100*sum(1 for x in cfb if x < 5)/len(cfb):.1f}%",
                        round(st.median(pan)), f"{100*st.median(rat):.1f}%"])
    a = res["AS"]["below10"]; b = res["AS"]["n"] - a
    c = res["WGS"]["below10"]; d = res["WGS"]["n"] - c
    o, lo, hi, corr = odds_ratio(a, b, c, d)
    p = fisher_one_sided(a, b, c, d)
    print(f"\nDP-{DP_FLOOR} floor: {a}/{a+b} adaptive-sampling vs {c}/{c+d} controls")
    print(f"  Fisher exact one-sided p = {p:.2e}")
    if c == 0:
        print("  no control below the floor: report the exact test, not an odds ratio")
        print(f"  (Haldane-corrected OR would be {o:.0f}, 95% CI {lo:.0f}-{hi:.0f})")
    else:
        print(f"  OR {o:.1f} (95% CI {lo:.1f}-{hi:.1f})")
    return res


def allele_frequency(rows, dep, out):
    with open(os.path.join(out, "allele_frequency.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["arm", "n_callable", "n_alleles", "n_Q_alleles", "Q_allele_freq", "carriers", "carrier_freq"])
        cells = {}
        for arm in ("AS", "WGS"):
            rs = [r for r in rows if r["arm"] == arm and (arm == "WGS" or r.get("enriched") == "yes")]
            gts = [dep[r["sample"]][1]["CFB"] for r in rs
                   if dep[r["sample"]][0].get("CFB") is not None
                   and dep[r["sample"]][0]["CFB"] >= AF_MIN_DP]
            n = len(gts); alt = sum(g.count("1") for g in gts)
            carr = sum(1 for g in gts if "1" in g)
            cells[arm] = (alt, 2 * n - alt)
            w.writerow([arm, n, 2 * n, alt, f"{100*alt/(2*n):.1f}%", carr, f"{100*carr/n:.1f}%"])
        (a, A), (b, B) = cells["AS"], cells["WGS"]
        print(f"\nProtective Q allele at DP>={AF_MIN_DP}: "
              f"{a}/{a+A} ({100*a/(a+A):.1f}%) vs {b}/{b+B} ({100*b/(b+B):.1f}%)")


def additional_file_1(rows, dep, out):
    with open(os.path.join(out, "Additional_file_1.csv"), "w") as fh:
        w = csv.writer(fh)
        w.writerow(["Depth threshold at CFB R32Q", "AS n", "AS %", "WGS n", "WGS %"])
        arms = {a: [r for r in rows if r["arm"] == a and (a == "WGS" or r.get("enriched") == "yes")]
                for a in ("AS", "WGS")}
        tot = {a: len(v) for a, v in arms.items()}
        w.writerow(["Cohort size", tot["AS"], "100.0", tot["WGS"], "100.0"])
        for thr in (1, 5, 10, 20):
            row = ["Depth %d or more" % thr]
            for a in ("AS", "WGS"):
                n = sum(1 for r in arms[a]
                        if (dep[r["sample"]][0].get("CFB") or 0) >= thr)
                row += [n, f"{100*n/tot[a]:.1f}"]
            w.writerow(row)


def date_classification(rows, dep, out):
    """Agreement between the run date in the CRAM @RG DT tag and the coverage
    signature. The switch date is the first run on the alt-free reference."""
    need("samtools")
    res = []
    for r in rows:
        if r["arm"] != "AS" or r.get("enriched") != "yes" or not r.get("cram"):
            continue
        hdr = sh(f"samtools view -H {r['cram']} 2>/dev/null | grep '^@RG'")
        dts = sorted(x[3:13] for x in hdr.split() if x.startswith("DT:"))
        idx, _ = depletion_index(dep[r["sample"]][0])
        if not dts or idx is None:
            continue
        res.append((dts[0], idx))
    if not res:
        print("\nno CRAM @RG DT tag found: date classification skipped")
        return
    a = sum(1 for d, i in res if d >= SWITCH_DATE and i >= 0.5)
    b = sum(1 for d, i in res if d >= SWITCH_DATE and i < 0.5)
    c = sum(1 for d, i in res if d < SWITCH_DATE and i >= 0.5)
    d_ = sum(1 for d, i in res if d < SWITCH_DATE and i < 0.5)
    o, lo, hi, _ = odds_ratio(a, b, c, d_)
    aft = [i for d, i in res if d >= SWITCH_DATE]; bef = [i for d, i in res if d < SWITCH_DATE]
    print(f"\nRun-date classification (switch {SWITCH_DATE}), n = {len(res)} with a DT tag")
    print(f"  on/after: n={len(aft)} median index {st.median(aft):.2f}")
    print(f"  before  : n={len(bef)} median index {st.median(bef):.2f}")
    print(f"  agreement {a+d_}/{len(res)} = {100*(a+d_)/len(res):.0f}%  "
          f"OR {o:.0f} (95% CI {lo:.0f}-{hi:.0f})  p = {fisher_one_sided(a,b,c,d_):.1e}")
    with open(os.path.join(out, "date_classification.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["run_date", "mhc_index"]); w.writerows(res)


def read_length(rows, out, reference):
    """Median aligned read length at the MHC and at CD46, primary alignments only."""
    need("samtools")
    ref = f"--reference {reference}" if reference else ""
    with open(os.path.join(out, "read_length.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "arm", "ref_has_alt", "median_MHC", "median_CD46",
                    "ratio", "pct_MHC_under_1kb"])
        for r in rows:
            if not r.get("cram"):
                continue
            med, short = {}, {}
            for tag, reg in RLEN_REGIONS.items():
                L = [len(x) for x in sh(
                    f"samtools view -F 0x900 {ref} {r['cram']} {reg} 2>/dev/null "
                    f"| cut -f10").split("\n") if x]
                if not L:
                    med[tag] = None; continue
                med[tag] = st.median(L)
                short[tag] = 100 * sum(1 for x in L if x < 1000) / len(L)
            if med.get("MHC") and med.get("CD46"):
                w.writerow([r["sample"], r["arm"], r.get("ref_has_alt", ""),
                            med["MHC"], med["CD46"],
                            f"{med['MHC']/med['CD46']:.2f}", f"{short['MHC']:.0f}"])


def table2(rows, out, reference, gene_bed):
    """Per-gene depth normalised to the median of C3 and CD46, split by the ALT
    content of the capture BED and of the capture reference."""
    need("samtools")
    if not gene_bed or not os.path.exists(gene_bed):
        print("\n--table2 needs --gene-bed (chrom, start, end, gene_name); skipped")
        return
    ref = f"--reference {reference}" if reference else ""
    per = {}
    for r in rows:
        if not r.get("cram") or r.get("enriched") != "yes":
            continue
        d = {}
        for line in sh(f"samtools bedcov -Q 0 {ref} {gene_bed} {r['cram']} 2>/dev/null").split("\n"):
            f = line.split("\t")
            if len(f) >= 5:
                span = int(f[2]) - int(f[1])
                if span: d[f[3]] = int(f[-1]) / span
        if d: per[r["sample"]] = d
    def cls(r):
        if r.get("ref_has_alt") == "no":  return "C"
        if r.get("ref_has_alt") != "yes": return None
        return {"yes": "A", "no": "B"}.get(r.get("bed_has_alt"))
    groups = collections.defaultdict(list)
    for r in rows:
        if r["sample"] in per and cls(r): groups[cls(r)].append(r["sample"])
    genes = sorted({g for d in per.values() for g in d})
    with open(os.path.join(out, "table2.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene"] + [f"{k} (n={len(groups[k])})" for k in "ABC"])
        for g in genes:
            row = [g]
            for k in "ABC":
                v = []
                for s in groups[k]:
                    ctl = [per[s].get(x) for x in ("C3", "CD46")]
                    ctl = [x for x in ctl if x]
                    if ctl and per[s].get(g): v.append(per[s][g] / st.median(ctl))
                row.append("%.2f (%.2f-%.2f)" % med_iqr(v) if len(v) > 3 else "-")
            w.writerow(row)


DERIVED_SPLIT = re.compile(r"\.(on|off)target\b")


def drop_derived_splits(rows):
    """A `<run>.ontarget` / `<run>.offtarget` directory holds a SPLIT of one run, not a
    second library. When the parent run is in the manifest too, counting both counts the
    same reads twice: it inflates n and silently duplicates one patient in every summary.
    When the split is the only directory for that patient it IS the sample, so it stays."""
    names = {r["sample"] for r in rows}
    dup = [r for r in rows
           if DERIVED_SPLIT.search(r["sample"]) and DERIVED_SPLIT.sub("", r["sample"]) in names]
    for r in dup:
        print("[WARN] dropping %s: a split of %s, which is already in the manifest"
              % (r["sample"], DERIVED_SPLIT.sub("", r["sample"])), file=sys.stderr)
    return [r for r in rows if r not in dup]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--reference", default=None, help="FASTA used to decode CRAM")
    ap.add_argument("--gene-bed", default=None, help="BED of gene intervals for Table 2")
    ap.add_argument("--read-length", action="store_true")
    ap.add_argument("--table2", action="store_true")
    a = ap.parse_args()
    need("bcftools")
    os.makedirs(a.outdir, exist_ok=True)
    rows = [r for r in csv.DictReader(open(a.manifest), delimiter="\t") if r.get("sample")]
    rows = drop_derived_splits(rows)
    print(f"{len(rows)} samples in manifest "
          f"({sum(1 for r in rows if r['arm']=='AS')} AS, {sum(1 for r in rows if r['arm']=='WGS')} WGS)")
    dep = collect_depths(rows)
    missing = [s for s, (d, _) in dep.items()
               if sum(1 for k in CONTROL_LOCI if d.get(k) is not None) < 3]
    if missing:
        print(f"[WARN] {len(missing)} sample(s) have fewer than 3 control loci with a depth "
              f"and are excluded from the depletion index", file=sys.stderr)
    for msg, n in WARNINGS.most_common():
        print(f"[WARN] x{n}: {msg}", file=sys.stderr)
    table1(rows, dep, a.outdir)
    allele_frequency(rows, dep, a.outdir)
    additional_file_1(rows, dep, a.outdir)
    date_classification(rows, dep, a.outdir)
    if a.read_length: read_length(rows, a.outdir, a.reference)
    if a.table2:      table2(rows, a.outdir, a.reference, a.gene_bed)
    print(f"\nwritten to {a.outdir}/")


if __name__ == "__main__":
    main()
