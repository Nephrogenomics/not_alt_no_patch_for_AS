#!/usr/bin/env python3
"""Clinical reach of the predicted loss: which disease genes lose reads under a capture reference with ALT
contigs or GRC patches (results/p14_gene_keep.tsv, primary-hit rule).

Inputs (not distributed; download them first):
  --gencc   GenCC submissions export (https://search.thegencc.org/download/action/submissions-export-tsv)
  --sf      ACMG SF gene list, one symbol per line (v3.3: Lee et al., Genet Med 2025, doi:10.1016/j.gim.2025.101454)
A gene counts as a disease gene when any GenCC submitter classifies it Definitive, Strong or Moderate.
With --af6 FILE, also writes Additional file 6: the keep-rate table plus, for every gene, its strongest GenCC
classification and whether it is on the ACMG SF list. The counts below another threshold are given by --cut.
The default threshold is 0.55 and not 0.5: a contig identical to the primary sequence leaves a keep-rate of about 0.5,
so a count "below 0.5" splits these genes at random. In brackets, the genes whose whole 95 % interval is below.
Outputs: <out>_genes.tsv (affected disease genes) and <out>_numbers.txt.
"""
import argparse, collections, csv

STRONG = ("Definitive", "Strong", "Moderate")
COLS = [("ALT", "keep_primaryhit_plus_ALT"), ("fix", "keep_primaryhit_plus_fix"),
        ("novel", "keep_primaryhit_plus_novel"), ("hg38.p14", "keep_primaryhit_hg38.p14")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--keep", default="results/p14_gene_keep.tsv")
    ap.add_argument("--gencc", required=True)
    ap.add_argument("--sf", required=True)
    ap.add_argument("--cut", type=float, default=0.55)
    ap.add_argument("--out", default="results/clinical_genes")
    ap.add_argument("--af6", help="also write Additional file 6 here")
    a = ap.parse_args()
    csv.field_size_limit(10 ** 9)
    G = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in csv.DictReader(open(a.gencc, encoding="utf-8", errors="ignore"), delimiter="\t"):
        G[r["gene_symbol"]][r["classification_title"]].add(r["disease_title"])
    sf = {l.strip() for l in open(a.sf) if l.strip()}
    ALL = list(csv.DictReader(open(a.keep), delimiter="\t"))
    R = [r for r in ALL if r["counterpart_class"] != "control"]

    def best(g):
        return next((k for k in STRONG + ("Supportive", "Limited") if k in G.get(g, {})), "")

    if a.af6:
        ranks = STRONG + ("Supportive", "Limited", "Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship")
        with open(a.af6, "w") as o:
            o.write("\t".join(list(ALL[0]) + ["gencc_best_classification", "acmg_sf_v3.3"]) + "\n")
            for r in ALL:
                b = next((k for k in ranks if k in G.get(r["gene"], {})), "none")
                o.write("\t".join(list(r.values()) + [b, "yes" if r["gene"] in sf else "no"]) + "\n")

    txt = [f"genes with a counterpart contig: {len(R)}; GenCC disease genes (Definitive/Strong/Moderate) among them: "
           f"{sum(best(r['gene']) in STRONG for r in R)}; ACMG SF v3.3 among them: {sum(r['gene'] in sf for r in R)}"]
    def sure(r, col, cut):
        hi = r.get(col.replace("keep_primaryhit_", "ci95_high_"))
        return hi is not None and float(hi) < cut
    for cut in (a.cut, 0.8):
        for lab, col in [("primary only", "keep_primaryhit_primary")] + COLS:
            hit = [r for r in R if float(r[col]) < cut]; s_ = [r for r in hit if sure(r, col, cut)]
            txt.append(f"keep < {cut} with {lab}: {len(hit)} genes [{len(s_)}], {sum(best(r['gene']) in STRONG for r in hit)} disease "
                       f"genes [{sum(best(r['gene']) in STRONG for r in s_)}], {sum(r['gene'] in sf for r in hit)} ACMG SF "
                       f"({', '.join(sorted(r['gene'] for r in hit if r['gene'] in sf))})")
    hit = [r for r in R if float(r["keep_primaryhit_hg38.p14"]) < a.cut and best(r["gene"]) in STRONG]
    rf = sorted(r["gene"] for r in hit if float(r["keep_readfish_hg38.p14"]) < 0.8)
    txt.append(f"of these disease genes, still < 0.8 under the readfish rule: {len(rf)} ({', '.join(rf)})")
    txt.append("ACMG SF genes with a counterpart (class: primary-only / +ALT / +fix / +novel / hg38.p14 / readfish):")
    for r in R:
        if r["gene"] in sf:
            txt.append(f"  {r['gene']} ({r['counterpart_class']}): {r['keep_primaryhit_primary']} / "
                       + " / ".join(r[c] for _, c in COLS) + f" / {r['keep_readfish_hg38.p14']}"
                       + (f"   hg38.p14 95 % CI {r['ci95_low_hg38.p14']}-{r['ci95_high_hg38.p14']}" if "ci95_low_hg38.p14" in r else ""))
    with open(f"{a.out}_genes.tsv", "w") as o:
        o.write("gene\tchrom\tstart\tend\tcounterpart_class\tkeep_primary_only\tkeep_plus_ALT\tkeep_plus_fix\t"
                "keep_plus_novel\tkeep_hg38p14\tkeep_readfish_hg38p14\tgencc_best\tacmg_sf_v3.3\tin_CKD_SU_V6\tdiseases\n")
        for r in sorted(hit, key=lambda r: float(r["keep_primaryhit_hg38.p14"])):
            dis = "; ".join(sorted({d for k in STRONG for d in G[r["gene"]].get(k, ())}))
            o.write("\t".join([r["gene"], r["chrom"], r["start"], r["end"], r["counterpart_class"],
                               r["keep_primaryhit_primary"]] + [r[c] for _, c in COLS] +
                              [r["keep_readfish_hg38.p14"], best(r["gene"]), "yes" if r["gene"] in sf else "no",
                               r["in_CKD_SU_V6"], dis]) + "\n")
    open(f"{a.out}_numbers.txt", "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
