#!/bin/bash
cd /workspace/lpa-horizon/data
rm -f 'finngen_R12_I9_${e}_matched.tsv'
for e in CHD MI_STRICT STR; do
  zcat finngen_R12_I9_$e.gz | awk -F'\t' 'NR==FNR{k[$1]=1;next} FNR==1{print;next} {n=split($5,a,","); for(i=1;i<=n;i++) if(a[i] in k){print; break}}' rsids_all.txt - > finngen_R12_I9_${e}_matched2.tsv &
done
wait
wc -l finngen_R12_I9_*_matched2.tsv
