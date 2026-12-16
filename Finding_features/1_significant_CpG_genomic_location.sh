#!/bin/bash
module load bedtools

#Locations of significant sites across the genome is required in BED format (chrom /t start /t stop)

####################
OUTDIR=/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir
REFERENCE=/project/ctb-grego/kinga/methylation_rockfish/reference_genomes/honeycomb/GCF_015220745.1_fSebUmb1.pri_genomic.gff
####################
mkdir -p "$OUTDIR"
#Select only gene annotations from reference.gff file

cat "$REFERENCE" |
awk -F'\t' '$3=="gene"' |

sort -k1,1 -k4,4n > "$OUTDIR/honeycomb_gene.gff"

#loop for all 3 species
SPECIES="YEYE REBS BOCA"

#Find genes closest to signficant CpGs

for species in $SPECIES; do
	echo "Processing ${species}"
	#sort CpGs
	sort -k1,1 -k2,2n  "$OUTDIR/../input/${species}_sig_cpgs.bed" > "$OUTDIR/${species}_sig_cpgs_sorted.bed"
	#now find the nearest gene for each CpG
	bedtools closest \
	-a "$OUTDIR/${species}_sig_cpgs_sorted.bed" \
	-b "$OUTDIR/honeycomb_gene.gff" \
	-D b \
	> "$OUTDIR/cpgs_nearest_gene_${species}.tsv"
done
