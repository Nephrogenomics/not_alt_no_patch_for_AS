#!/bin/bash
#SBATCH --job-name=noalt_m5prep
#SBATCH --cpus-per-task=8 --mem=40G --time=04:00:00
#SBATCH --output=m5_prep.%j.log
# hg38.p14 (UCSC) on the cluster: full assembly, primary assembly, list of non-primary contigs, minimap2 indexes.
set -euo pipefail
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc bcftools/1.23.1/gcc minimap2/2.31/gcc
D="${WORKDIR:?folder that holds these scripts and receives the output}"; cd "$D"; mkdir -p ref tmp out
python3 - <<'PY'
import gzip
full = open("ref/p14_full.fa", "w"); prim = open("ref/p14_primary.fa", "w"); alt = open("ref/alt_names.txt", "w"); n = [0, 0]; w = None
with gzip.open("hg38.p14.fa.gz", "rt") as fh:
    for ln in fh:
        if ln[0] == ">":
            name = ln[1:].split()[0]; p = not (name.endswith("_alt") or name.endswith("_fix")); n[p] += 1
            w = [full, prim] if p else [full]
            if not p: alt.write(name + "\n")
        for o in w: o.write(ln)
print("contigs: non-primary %d, primary %d" % tuple(n))
PY
samtools faidx ref/p14_full.fa; samtools faidx ref/p14_primary.fa
minimap2 -x map-ont -t 8 -d ref/p14_full.mmi ref/p14_full.fa 2> ref/mmi_full.log
minimap2 -x map-ont -t 8 -d ref/p14_primary.mmi ref/p14_primary.fa 2> ref/mmi_primary.log
grep -c "distinct minimizers" ref/mmi_full.log ref/mmi_primary.log || true      # 1 each = index in one part
awk -F'\t' '$6=="yes"' m5_genes.bed | cut -f1-4 | sort -k1,1 -k2,2n > m5_panel.bed
cut -f1-4 m5_genes.bed | sort -k1,1 -k2,2n > m5_all.bed
python3 select_samples.py "${MANIFEST:?cohort manifest, as for cohort/reproduce_no_alt_no_patch.py}" m5sel.tsv
{ awk -F'\t' '$2=="N"{print $1"\t"$4"\tm5_panel.bed"}' m5sel.tsv; awk -F'\t' '$2=="W" && ++n<=20{print $1"\t"$4"\tm5_all.bed"}' m5sel.tsv; } > m5_tasks.tsv
echo "tasks: $(wc -l < m5_tasks.tsv)"; echo DONE
