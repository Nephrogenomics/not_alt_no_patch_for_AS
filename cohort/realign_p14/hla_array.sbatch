#!/bin/bash
#SBATCH --job-name=noalt_hla
#SBATCH --cpus-per-task=8 --mem=40G --time=06:00:00
#SBATCH --array=1-43%8
#SBATCH --output=hla_%a.%A.log
# Real reads of the HLA genes: minimap2 with several --alt-drop values, per-read scores, and the same reads cut into 150-base fragments for bwa mem.
set -uo pipefail
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc bcftools/1.23.1/gcc minimap2/2.31/gcc bwa/0.7.18/gcc
D="${WORKDIR:?folder prepared by m5_prep.sbatch, with these scripts}"; cd "$D"
REF="${REF:?FASTA of the GRCh38 no-ALT analysis set, used to decode the CRAM files}"
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" m5_tasks.tsv); [ -z "$L" ] && { echo "no task"; exit 0; }
code=$(echo "$L" | cut -f1); cram=$(echo "$L" | cut -f2); bed=hla.bed
T=tmp_hla/$code; mkdir -p "$T" out_hla
samtools view -@ 4 -u -M -L "$bed" -F 0x904 --reference "$REF" "$cram" | samtools fastq -@ 2 - 2> "$T/fastq.log" | gzip -1 > "$T/reads.fq.gz"
tail -1 "$T/fastq.log"
python3 hla_chop.py "$T/reads.fq.gz" 150 | gzip -1 > "$T/frag.fq.gz"
call() {   # bam, fasta, cfg
  bcftools mpileup -f "$2" -R "$bed" -q 20 -Q 10 -B -I -d 5000 -a AD -Ou "$1" 2> "$T/pile.$3.log" | bcftools call -mv -Ou 2>> "$T/pile.$3.log" \
    | bcftools view -v snps -i 'QUAL>=30 && INFO/DP>=10' -Ou | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' > "$T/$3.snv.tsv"
  for q in 20 1; do samtools bedcov -Q $q "$bed" "$1" | cut -f5 > "$T/c.$q.$3"; done
  samtools idxstats "$1" | awk -v c=$3 '{t+=$3} $1~/_alt$|_fix$/{a+=$3} END{print c"\t"a+0"\t"t}' >> "$T/offprimary.tsv"
}
: > "$T/offprimary.tsv"
for cfg in prim full alt015 alt030 alt050 alt080; do
  case $cfg in prim) idx=ref/p14_primary.mmi; fa=ref/p14_primary.fa; x="";; full) idx=ref/p14_full.mmi; fa=ref/p14_full.fa; x="";;
    alt*) idx=ref/p14_full.mmi; fa=ref/p14_full.fa; x="--alt ref/alt_names.txt --alt-drop 0.${cfg#alt0}";; esac
  minimap2 -ax map-ont --secondary=no -t 8 $x "$idx" "$T/reads.fq.gz" 2> "$T/mm2.$cfg.log" | samtools sort -@ 2 -m 2G -o "$T/$cfg.bam" - && samtools index "$T/$cfg.bam"
  call "$T/$cfg.bam" "$fa" $cfg
  samtools view -F 0x904 "$T/$cfg.bam" | python3 hla_reads.py > "$T/$cfg.reads.tsv"
done
for cfg in bwa_prim bwa_full bwa_alt; do
  case $cfg in bwa_prim) idx=ref_bwa/p14_primary.fa; x="";; bwa_full) idx=ref_bwa/p14_full.fa; x="-j";; bwa_alt) idx=ref_bwa/p14_full.fa; x="";; esac
  bwa mem -t 8 $x "$idx" "$T/frag.fq.gz" 2> "$T/$cfg.log" | samtools sort -@ 2 -m 2G -o "$T/$cfg.bam" - && samtools index "$T/$cfg.bam"
  call "$T/$cfg.bam" "$idx" $cfg
done
python3 hla_sample.py "$code" "$T" "$bed" "out_hla" && rm -f "$T"/*.bam "$T"/*.bai "$T"/*.fq.gz "$T"/*.reads.tsv
echo "DONE $code $(wc -l < out_hla/$code.genes.tsv) rows"
