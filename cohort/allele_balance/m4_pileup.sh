#!/bin/bash
# m4_pileup.sh <code> <cram> <mode cand|sites> : allele counts in the regions (MAPQ >= 20, base quality >= 10, no indel)
set -uo pipefail
code=$1; cram=$2; mode=$3; D=$(dirname "$0")
REF="${REF:?FASTA of the GRCh38 no-ALT analysis set, used to decode the CRAM files}"
if [ "$mode" = cand ]; then
  echo -e "$code\t$(samtools view -H "$cram" 2>/dev/null | grep -c '^@SQ')" > "$D/pile/$code.nsq"
  bcftools mpileup -f "$REF" -R "$D/m4_regions.bed" -a FORMAT/AD -q 20 -Q 10 -B -I -d 10000 --ignore-RG -Ou "$cram" 2> "$D/pile/$code.cand.err" \
   | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
   | awk -F'\t' 'BEGIN{OFS="\t"}{n=split($5,a,","); split($4,b,","); d=0; for(i=1;i<=n;i++)d+=a[i]; dsum+=d; npos++; if(n>=2 && a[2]>=2 && d>=6 && a[2]/d>=0.15 && b[1]!="<*>") print $1,$2,$3,b[1],a[1],a[2]} END{print "#positions",npos,"sumdepth",dsum}' \
   > "$D/pile/$code.cand.tsv"
else
  bcftools mpileup -f "$REF" -T "$D/sites.pos.tsv" -a FORMAT/AD -q 20 -Q 10 -B -I -d 10000 --ignore-RG -Ou "$cram" 2> "$D/pile/$code.sites.err" \
   | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$D/pile/$code.sites.tsv"
fi
