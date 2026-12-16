#!/bin/bash
module load bedtools

#Keep only the annotations with "gene"
zcat "/project/ctb-grego/kinga/methylation_rockfish/reference_genomes/honeycomb/GCF_015220745.1_fSebUmb1.pri_genomic.gff.gz" |
awk -F'\t' '$3=="gene"' |
sort -k1,1 -k4,4n > "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/gff_analysis/honeycomb_gene.gff"

#loop for all 3 species 
SPECIES="YEYE REBS BOCA"

for species in $SPECIES; do 
	echo "Processing ${species}"
	#sort CpGs
	sort -k1,1 -k2,2n  "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/${species}_sig_cpgs.bed" > "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/gff_analysis/${species}_sig_cpgs_sorted.bed"
	#now find the nearest gene for each CpG
	bedtools closest \
	-a "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/gff_analysis/${species}_sig_cpgs_sorted.bed" \
	-b "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/gff_analysis/honeycomb_gene.gff" \
	-D b \
	> "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/gff_analysis/cpgs_nearest_gene_${species}.tsv"
done
