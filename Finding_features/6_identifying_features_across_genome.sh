#!/bin/bash
module load bedtools

###################
OUTDIR=/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir
GFF=$OUTDIR/features_with_introns.gff
FAI=/project/ctb-grego/kinga/methylation_rockfish/reference_genomes/honeycomb/GCF_015220745.1_fSebUmb1.pri_genomic.fa.fai
ISL=$OUTDIR/cpg_islands.tsv
RMOUT=$OUTDIR/GCF_015220745.1.fna.out
###################
cd $OUTDIR

# chromosome sizes, sorted the same way as BEDs
cut -f1,2 $FAI | sort -k1,1 > genome.txt

# 1. GFF features -> BED (name = feature type). GFF is 1-based, BED is 0-based
cat $GFF | grep -v '^#' |
awk -F'\t' 'BEGIN{OFS="\t"} $3!="region" && $3!="cDNA_match" {print $1,$4-1,$5,$3,".",$7}' |
sort -k1,1 -k2,2n > gff_features.bed

# 2. promoters: 2 kb upstream of TSS, strand-aware
awk '$4=="gene"' gff_features.bed |
bedtools flank -i - -g genome.txt -l 2000 -r 0 -s |
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"promoter",".",$6}' > promoters.bed

# 3. CpG islands (skip header, start0)
awk -F'\t' 'BEGIN{OFS="\t"} NR>1 {print $1,$2,$3,"CpG_island",".","."}' $ISL |
sort -k1,1 -k2,2n > islands.bed
bedtools merge -i islands.bed > islands_merged.bed   # so neighbouring islands are not mis-called as shores

# 4. shores = within 2 kb of an island, minus the island itself
bedtools slop -i islands_merged.bed -g genome.txt -b 2000 > islands_2kb.bed
bedtools subtract -a islands_2kb.bed -b islands_merged.bed |
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"CpG_shore",".","."}' > shores.bed

# 5. shelves = 2-4 kb from an island (beyond shores), minus shore and island
bedtools slop -i islands_merged.bed -g genome.txt -b 4000 > islands_4kb.bed
bedtools subtract -a islands_4kb.bed -b islands_2kb.bed |
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"CpG_shelf",".","."}' > shelves.bed

RMOUT=/project/ctb-grego/sharing/honeycomb_TE/GCF_015220745.1.fna.out

# 6. transposable elements (classified only), merged so overlapping/adjacent fragments aren't double counted
tail -n +4 $RMOUT | awk 'BEGIN{OFS="\t"}
  $11 ~ /^(DNA|LINE|LTR|PLE|RC|Retroposon|SINE)/ {print $5,$6-1,$7}' |
sort -k1,1 -k2,2n |
bedtools merge -i - |
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"TE",".","."}' > tes.bed

# 7. microsatellites (Simple_repeat only)
tail -n +4 $RMOUT | awk 'BEGIN{OFS="\t"}
  $11 ~ /^Simple_repeat/ {print $5,$6-1,$7}' |
sort -k1,1 -k2,2n |
bedtools merge -i - |
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"microsatellite",".","."}' > microsatellites.bed

# 8. combine everything
cat gff_features.bed promoters.bed islands.bed shores.bed shelves.bed tes.bed microsatellites.bed |
sort -k1,1 -k2,2n > all_features.bed
