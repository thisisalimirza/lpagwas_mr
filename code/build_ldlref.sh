#!/bin/bash
# Build a 1000 Genomes Phase 3 EUR (503) PLINK reference for the genome-wide LDL-C instruments (biallelic SNPs, IDs chr:pos)
set -e
cd /workspace/lpa-horizon/data/ld/ldl
# chr6: subset the full chromosome file locally (remote region streaming was too slow)
if [ ! -s c6_local.vcf.gz ]; then
  tabix -f -p vcf full_chr6.vcf.gz
  bcftools view -R s6.txt -S ../eur.txt --force-samples full_chr6.vcf.gz -Oz -o c6_local.vcf.gz
fi
rm -f parts.txt
for c in $(seq 1 22); do
  f=c$c.vcf.gz; [ $c -eq 6 ] && f=c6_local.vcf.gz
  bcftools view -m2 -M2 -v snps $f -Ou | bcftools norm -d all -Ou | bcftools annotate --set-id '%CHROM:%POS' -Oz -o p$c.vcf.gz
  echo p$c.vcf.gz >> parts.txt
done
bcftools concat -f parts.txt -Oz -o ldl_all.vcf.gz
plink1.9 --vcf ldl_all.vcf.gz --keep-allele-order --make-bed --out ../ldlref > /dev/null
grep -E "variants (loaded|and)" ../ldlref.log
rm -f p*.vcf.gz parts.txt
