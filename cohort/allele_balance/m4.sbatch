#!/bin/bash
#SBATCH --job-name=noalt_m4
#SBATCH --cpus-per-task=8 --mem=16G --time=08:00:00
#SBATCH --output=m4.%j.log
# Allele balance at heterozygous sites: C2-CFB, HLA and control genes, by capture reference.
source /etc/profile.d/00-modulepath.sh; source /usr/share/lmod/lmod/init/bash
module load samtools/1.23.1/gcc bcftools/1.23.1/gcc
D="${WORKDIR:?folder that holds these scripts and receives the output}"; cd "$D"; mkdir -p pile
python3 select_samples.py "${MANIFEST:?cohort manifest, as for cohort/reproduce_no_alt_no_patch.py}" samples.tsv
cut -f1,4 samples.tsv | xargs -P 8 -n 2 sh -c 'bash "$0/m4_pileup.sh" "$1" "$2" cand' "$D"
python3 m4_analyse.py sites
cut -f1,4 samples.tsv | xargs -P 8 -n 2 sh -c 'bash "$0/m4_pileup.sh" "$1" "$2" sites' "$D"
python3 m4_analyse.py stats > m4_summary.txt 2> m4_analyse.err
echo "errors: $(cat pile/*.err | grep -v -c 'max_depth\|maximum number of reads' )"
echo DONE
