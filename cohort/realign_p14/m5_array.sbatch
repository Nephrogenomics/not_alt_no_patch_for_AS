#!/bin/bash
#SBATCH --job-name=noalt_m5
#SBATCH --cpus-per-task=8 --mem=40G --time=08:00:00
#SBATCH --array=1-43%8
#SBATCH --output=m5_%a.%A.log
# Real reads of the gene regions, re-aligned to hg38.p14: primary assembly, full assembly, full assembly with --alt.
set -uo pipefail
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc bcftools/1.23.1/gcc minimap2/2.31/gcc
D="${WORKDIR:?folder that holds these scripts and receives the output}"; cd "$D"
REF="${REF:?FASTA of the GRCh38 no-ALT analysis set, used to decode the CRAM files}"
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" m5_tasks.tsv); [ -z "$L" ] && { echo "no task"; exit 0; }
code=$(echo "$L" | cut -f1); cram=$(echo "$L" | cut -f2); bed=$(echo "$L" | cut -f3)
T=tmp/$code; mkdir -p "$T" out
samtools view -@ 4 -u -M -L "$bed" -F 0x904 --reference "$REF" "$cram" | samtools fastq -@ 2 - 2> "$T/fastq.log" | gzip -1 > "$T/reads.fq.gz"
tail -1 "$T/fastq.log"
for cfg in prim full alt; do
  case $cfg in prim) idx=ref/p14_primary.mmi; fa=ref/p14_primary.fa; x="";; full) idx=ref/p14_full.mmi; fa=ref/p14_full.fa; x="";; alt) idx=ref/p14_full.mmi; fa=ref/p14_full.fa; x="--alt ref/alt_names.txt";; esac
  minimap2 -ax map-ont --secondary=no -t 8 $x "$idx" "$T/reads.fq.gz" 2> "$T/mm2.$cfg.log" | samtools sort -@ 2 -m 2G -o "$T/$cfg.bam" - && samtools index "$T/$cfg.bam"
  bcftools mpileup -f "$fa" -R "$bed" -q 20 -Q 10 -B -I -d 5000 -a AD -Ou "$T/$cfg.bam" 2> "$T/pile.$cfg.log" | bcftools call -mv -Ou 2>> "$T/pile.$cfg.log" \
    | bcftools view -v snps -i 'QUAL>=30 && INFO/DP>=10' -Ou | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' > "$T/$cfg.snv.tsv"
  samtools view -c -F 0x904 "$T/$cfg.bam" > "$T/$cfg.nreads"
done
# one bedcov per BAM: the contig order differs between the two references, and bedcov reads several BAMs with the first header
for q in 20 5 1; do
  for cfg in prim full alt; do samtools bedcov -Q $q "$bed" "$T/$cfg.bam" | cut -f5 > "$T/c.$q.$cfg"; done
  paste <(cut -f1-4 "$bed") "$T/c.$q.prim" "$T/c.$q.full" "$T/c.$q.alt" > "$T/cov$q.tsv"
done
for cfg in full alt; do samtools idxstats "$T/$cfg.bam" | awk -v c=$cfg '{t+=$3} $1~/_alt$|_fix$/{a+=$3} END{print c"\t"a+0"\t"t}'; done > "out/$code.offprimary.tsv"
python3 m5_sample.py "$code" "$T" "$bed" > "out/$code.genes.tsv" && rm -f "$T"/*.bam "$T"/*.bai "$T/reads.fq.gz"
echo "DONE $code $(wc -l < out/$code.genes.tsv) genes; reads $(cat $T/prim.nreads) $(cat $T/full.nreads) $(cat $T/alt.nreads)"
