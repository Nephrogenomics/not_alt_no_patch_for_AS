#!/usr/bin/env python3
"""Direct evidence of ejection: MinKNOW's own record of what happened to the reads at CFB.

Usage: endreason_analysis.py <run-report dir> <sample key TSV> <Supplementary Data 2 TSV>

This analysis joins read identifiers from the CRAMs to MinKNOW run reports, so it cannot run on the public files alone:
the read-level tables and the sample key (columns original_sample, code) hold internal sample names and stay with the
authors. It is deposited so that the procedure behind the run-report results is explicit.

Inputs in <run-report dir>:
  cfb_reads.local.tsv   sample, locus (CFB/CD46/C4), read_id, read length, pod5 source (fn tag)
  as_decisions.tsv      key, read_id, batch_time, decision   (other_reports/adaptive_sampling_*.csv)
  seqsum_endreason.tsv  key, read_id, end_reason, length     (sequencing_summary_*.txt)
A read is "rejected" when MinKNOW logged an unblock for it (AS log) or when its end_reason is exactly
data_service_unblock_mux_change (sequencing summary). Output: per sample x locus, and per group.
"""
import csv, os, re, sys, statistics as st
from collections import defaultdict, Counter
if len(sys.argv) != 4: sys.exit(__doc__)
ER, KEY, AF2 = sys.argv[1:4]
key = {r["original_sample"]: r["code"] for r in csv.DictReader(open(KEY), delimiter="\t")}
idx = {r["code"]: r for r in csv.DictReader(open(AF2), delimiter="\t")}
def group(code):
    r = idx[code]
    if r["excluded_from_analysis"] != "no": return "excluded"
    return "ALT-bearing" if r["capture_reference_ALT"] == "ALT-bearing" else "alt-free"
dec = defaultdict(set)
for f in ("as_decisions.tsv",):
    for p in (os.path.join(ER, "grenier", f), os.path.join(ER, "mesu", f)):
        if os.path.exists(p):
            for l in open(p):
                k, rid, bt, d = l.rstrip("\n").split("\t"); dec[rid].add(d)
endr = {}
for p in (os.path.join(ER, "grenier", "seqsum_endreason.tsv"), os.path.join(ER, "mesu", "seqsum_endreason.tsv")):
    if os.path.exists(p):
        for l in open(p):
            k, rid, e, L = l.rstrip("\n").split("\t"); endr[rid] = e
def status(rid):
    if rid in endr:
        return "rejected" if endr[rid].startswith("data_service_unblock") else "read to the end"   # adaptive-sampling unblocks only; unblock_mux_change (MinKNOW mux scan) is not a rejection
    if rid in dec:
        d = dec[rid]
        if "unblock" in d or "unblock_hit_outside_bed" in d: return "rejected"
        if "stop_receiving" in d: return "read to the end"
        return "no decision"
    return None
per = defaultdict(lambda: defaultdict(list))   # code -> locus -> [(status, length)]
src = Counter()
for l in open(os.path.join(ER, "cfb_reads.local.tsv")):
    s, loc, rid, L, fn = l.rstrip("\n").split("\t")
    c = key.get(s)
    if not c or c not in idx: continue
    stt = status(rid)
    if stt is None: continue
    src["seqsum" if rid in endr else "AS log"] += 1
    per[c][loc].append((stt, int(L)))
rows = []
for c, d in sorted(per.items()):
    out = {"code": c, "group": group(c), "source": "seqsum" if any(r in endr for r in []) else ""}
    for loc in ("CFB", "C4", "CD46"):
        v = d.get(loc, [])
        n = len(v); rej = sum(1 for s_, _ in v if s_ == "rejected")
        short = [L for s_, L in v if L < 1000]; short_rej = sum(1 for s_, L in v if L < 1000 and s_ == "rejected")
        out[loc + "_n"] = n; out[loc + "_rejected"] = ("%.3f" % (rej / n)) if n else "NA"
        out[loc + "_short"] = ("%.3f" % (len(short) / n)) if n else "NA"
        out[loc + "_short_that_are_rejected"] = ("%.3f" % (short_rej / len(short))) if short else "NA"
    rows.append(out)
cols = ["code", "group"] + [loc + suf for loc in ("CFB", "C4", "CD46") for suf in ("_n", "_rejected", "_short", "_short_that_are_rejected")]
with open(os.path.join(ER, "endreason_per_sample.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
print("reads classified by source:", dict(src)); print("samples with a log:", len(rows), Counter(r["group"] for r in rows))
def med(g, col, minn=10):
    v = [float(r[col]) for r in rows if r["group"] == g and r[col] != "NA" and r[col.split("_")[0] + "_n"] >= minn]
    return ("%.2f (n=%d, IQR %.2f-%.2f)" % (st.median(v), len(v), *(st.quantiles(v, n=4)[0::2]))) if len(v) >= 2 else ("%s (n=%d)" % (v, len(v)))
for g in ("ALT-bearing", "alt-free", "excluded"):
    print("\n==", g)
    for loc in ("CFB", "C4", "CD46"):
        print("  %-5s rejected %s | short %s | short reads that are rejected %s" % (loc, med(g, loc + "_rejected"), med(g, loc + "_short"), med(g, loc + "_short_that_are_rejected")))
