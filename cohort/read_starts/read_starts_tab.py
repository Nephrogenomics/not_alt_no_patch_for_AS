#!/usr/bin/env python3
"""Cross-tabulate where the first bases of a real read align on a capture reference against MinKNOW's record for that read.
Usage: er2_tab.py ENDREASON_DIR OUT.tsv name=paf [name=paf ...]   -> counts only"""
import sys, os, collections
ER, OUT = sys.argv[1:3]
dec = collections.defaultdict(set); endr = {}
for sub in ("gren", "out_mesu"):
    p = os.path.join(ER, sub, "as_decisions.tsv")
    if os.path.exists(p):
        for l in open(p):
            k, rid, bt, d = l.rstrip("\n").split("\t"); dec[rid].add(d)
    p = os.path.join(ER, sub, "seqsum_endreason.tsv")
    if os.path.exists(p):
        for l in open(p):
            k, rid, e, L = l.rstrip("\n").split("\t"); endr[rid] = e
def status(rid):
    if rid in endr: return "rejected" if endr[rid].startswith("data_service_unblock") else "read_to_end"
    if rid in dec:
        d = dec[rid]
        if "unblock" in d or "unblock_hit_outside_bed" in d: return "rejected"
        if "stop_receiving" in d: return "read_to_end"
        return "no_decision"
    return "no_record"
LOC = {"CFB": ("chr6", 31.8e6, 32.1e6), "C4": ("chr6", 31.8e6, 32.1e6), "CD46": ("chr1", 207.6e6, 207.9e6)}
def cls(ctg, pos, locus):
    if ctg.startswith("HLA-"): return "HLA_contig"
    if ctg.endswith("_alt"): return "ALT_contig"
    if "decoy" in ctg or ctg == "chrEBV" or "_random" in ctg or ctg.startswith("chrUn"): return "decoy_or_unplaced"
    c, a, b = LOC[locus]
    return "primary_at_locus" if ctg == c and a <= pos <= b else "primary_elsewhere"
T = collections.Counter(); S = collections.Counter(); allr = {}
for spec in sys.argv[3:]:
    name, paf = spec.split("=", 1); best = {}
    for l in open(paf):
        x = l.rstrip("\n").split("\t")
        if "tp:A:S" in x[12:]: continue
        if x[0] not in best or int(x[9]) > int(best[x[0]][9]): best[x[0]] = x
    fq = paf.rsplit(".", 2)[0] if False else None
    for q in open(os.path.join(os.path.dirname(paf), "names.txt")):
        q = q.strip(); code, locus, rid, L = q.split("|")
        st = status(rid); grp = code[0]
        if q in best:
            x = best[q]; k = cls(x[5], int(x[7]), locus); mq = "mapq0" if int(x[11]) == 0 else "mapq>=1"
        else: k, mq = "unmapped", "NA"
        T[(name, grp, locus, k, mq, st)] += 1
        S[(name, grp, locus, code, k in ("HLA_contig", "ALT_contig"), st)] += 1
with open(OUT, "w") as o:
    o.write("config\tgroup\tlocus\tprefix_primary_hit\tmapq\tminknow_record\tn_reads\n")
    for k in sorted(T): o.write("\t".join(map(str, k)) + f"\t{T[k]}\n")
# per-library agreement: rejected fraction among reads whose prefix hits an ALT/HLA contig, and among the others
with open(OUT.replace(".tsv", "_by_library.tsv"), "w") as o:
    o.write("config\tgroup\tlocus\tlibrary\tprefix_on_ALT_or_HLA\tn_rejected\tn_read_to_end\tn_other\n")
    agg = collections.defaultdict(lambda: [0, 0, 0])
    for (name, grp, locus, code, on, st), n in S.items():
        agg[(name, grp, locus, code, on)][0 if st == "rejected" else 1 if st == "read_to_end" else 2] += n
    for k in sorted(agg): o.write("\t".join(map(str, k)) + "\t" + "\t".join(map(str, agg[k])) + "\n")
print("rows", len(T))
