#!/usr/bin/env python3
"""Table 3 of the manuscript: ten genes of clinical interest, by reference, at capture and at alignment.
Reads results/p14_gene_keep.tsv (emulated capture), results/realreads_p14_genes.tsv (real long reads re-aligned to
hg38.p14) and results/shortread_genes.tsv (simulated 2x150 reads, bwa-mem with the standard list of 261 ALT contigs).
Writes results/table3_ten_genes.tsv."""
import csv, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
ld = lambda f: {x["gene"]: x for x in csv.DictReader(open(os.path.join(R, f)), delimiter="\t")}
k, rr, s = ld("p14_gene_keep.tsv"), ld("realreads_p14_genes.tsv"), ld("shortread_genes.tsv")
GENES = ["CFB", "C2", "TNXB", "CYP21A2", "ADAMTS13", "PTEN", "ACTN4", "WDR45", "HLA-A", "HLA-DRB1"]
COPY = {"alt": "ALT haplotype", "fix": "Fix patch", "novel": "Novel patch"}
f = lambda x: "%.2f" % float(x)
with open(os.path.join(R, "table3_ten_genes.tsv"), "w") as o:
    o.write("gene\tcopy\tAS_primary\tAS_plus_ALT\tAS_hg38p14\tlong_real_hg38p14_default\tlong_real_hg38p14_alt_option\t"
            "short_bwa_primary\tshort_bwa_plus_ALT_standard_list\tshort_bwa_hg38p14_standard_list\t"
            "short_bwa_plus_ALT_no_list\tshort_bwa_hg38p14_full_list\n")
    for g in GENES:
        a, b, c = k[g], rr[g], s[g]
        o.write("\t".join([g, COPY[a["counterpart_class"]], f(a["keep_primaryhit_primary"]), f(a["keep_primaryhit_plus_ALT"]),
                           f(a["keep_primaryhit_hg38.p14"]), f(b["median_ratio_p14"]), f(b["median_ratio_p14_alt"]),
                           f(c["bwa_primary_150"]), f(c["bwa_plusALT_alt261_150"]), f(c["bwa_p14_alt261only_150"]),
                           f(c["bwa_plusALT_150"]), f(c["bwa_p14_altaware_150"])]) + "\n")
