#!/bin/bash
#SBATCH --job-name=noalt_hlaprep
#SBATCH --cpus-per-task=2 --mem=24G --time=06:00:00
#SBATCH --output=hla_prep.%j.log
# bwa indexes of hg38.p14 (full and primary) and the bed of the HLA genes with four controls.
set -euo pipefail
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc bwa/0.7.18/gcc
D="${WORKDIR:?folder prepared by m5_prep.sbatch, with these scripts}"; cd "$D"; mkdir -p ref_bwa out_hla tmp_hla
awk -F'\t' '$4~/^HLA|^C4[AB]$|^CFB$|^ADAMTS13$/' m5_genes.bed | cut -f1-4 | sort -k1,1 -k2,2n > hla.bed
wc -l hla.bed
for f in p14_full p14_primary; do [ -e ref_bwa/$f.fa ] || ln -s "$D/ref/$f.fa" ref_bwa/$f.fa; [ -e ref_bwa/$f.fa.fai ] || ln -s "$D/ref/$f.fa.fai" ref_bwa/$f.fa.fai; done
cp ref/alt_names.txt ref_bwa/p14_full.fa.alt
for f in p14_full p14_primary; do ( [ -s ref_bwa/$f.fa.sa ] || bwa index -a bwtsw ref_bwa/$f.fa > ref_bwa/index_$f.log 2>&1 ) & done
wait
ls -la ref_bwa | awk '{print $5, $NF}'
[ -s ref_bwa/p14_full.fa.sa ] && [ -s ref_bwa/p14_primary.fa.sa ] && echo DONE
