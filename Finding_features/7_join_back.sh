#!/bin/bash
set -euo pipefail
module load r bedtools

#Rscript export_cpg_beds.R

for sp in YEYE REBS BOCA; do
  bedtools intersect -a outdir/${sp}_all_cpgs.bed -b outdir/all_features.bed -loj |
  cut -f4,8 |
  bedtools groupby -g 1 -c 2 -o distinct > outdir/${sp}_cpg_feature_annotation.tsv
done

Rscript export plotting_df.R
