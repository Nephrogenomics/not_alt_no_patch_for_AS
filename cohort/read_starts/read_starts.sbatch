#!/bin/bash
#SBATCH --job-name=noalt_starts
#SBATCH --cpus-per-task=8 --mem=64G --time=06:00:00
#SBATCH --output=read_starts.%j.log
# First 450 bases of the real reads that have a MinKNOW record, aligned to hs38DH and to the GRCh38 no-ALT analysis set
# (short-read preset and map-ont), then cross-tabulated with the record of each read (Additional file 11).
# WORKDIR holds these scripts; ENDREASON the output of cohort/endreason_analysis.py (cfb_reads.tsv, */as_decisions.tsv,
# */seqsum_endreason.tsv); SAMPLES the folder with samples_key.tsv and samples.tsv (cohort/realign_p14/select_samples.py).
set -uo pipefail
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc minimap2/2.31/gcc
D="${WORKDIR:?}"; E="${ENDREASON:?}"; M="${SAMPLES:?}"; REF="${NOALT_FA:?GRCh38 no-ALT analysis set}"; HS="${HS38DH_FA:?hs38DH.fa}"
cd "$D"; mkdir -p tmp out
python3 read_starts_extract.py $E/cfb_reads.tsv $M/samples_key.tsv $M/samples.tsv $REF 450 tmp/prefix.fq
awk 'NR%4==1{print substr($1,2)}' tmp/prefix.fq > tmp/names.txt; wc -l < tmp/names.txt
specs=""
for r in hs38DH noalt; do
  case $r in hs38DH) fa=$HS;; noalt) fa=$REF;; esac
  for p in sr map-ont; do
    minimap2 -cx $p --secondary=no -t 8 "$fa" tmp/prefix.fq > tmp/$r.$p.paf 2> tmp/$r.$p.log; tail -1 tmp/$r.$p.log
    specs="$specs ${r}_$p=tmp/$r.$p.paf"
  done
done
# the read starts and alignments stay on the cluster and are removed; only counts leave it
python3 read_starts_tab.py $E out/read_starts_crosstab.tsv $specs && rm -f tmp/prefix.fq tmp/*.paf
echo "DONE $(wc -l < out/read_starts_crosstab.tsv) rows"
