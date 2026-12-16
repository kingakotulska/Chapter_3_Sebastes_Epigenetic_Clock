#!/bin/bash
module load bedtools

####################
OUTDIR=/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir
####################

cat $OUTDIR/GCF_015220745.1_with_utrs.gff3 |
grep -v '^#' |
awk -F'\t' '$3!="region" && $3!="cDNA_match"' |
sort -k1,1 -k4,4n > $OUTDIR/features.gff

#Simple count to see how many cpgs in each feature
echo -e "species\ttype\tn_cpgs" > ${OUTDIR}/cpg_feature_counts.tsv

for species in YEYE REBS BOCA; do
    CPG=${OUTDIR}/${species}_sig_cpgs_sorted.bed

    for type in five_prime_UTR three_prime_UTR CDS exon gene mRNA transcript lnc_RNA pseudogene; do
        awk -F'\t' -v t=$type '$3==t' ${OUTDIR}/features.gff > ${OUTDIR}/tmp_${type}.gff
        n=$(bedtools intersect -u -a $CPG -b ${OUTDIR}/tmp_${type}.gff | wc -l)
        echo -e "${species}\t${type}\t${n}" >> ${OUTDIR}/cpg_feature_counts.tsv
    done

    # CpGs not in any gene
    awk -F'\t' '$3=="gene"' ${OUTDIR}/features.gff > ${OUTDIR}/tmp_gene.gff
    n=$(bedtools intersect -v -a $CPG -b ${OUTDIR}/tmp_gene.gff | wc -l)
    echo -e "${species}\tintergenic\t${n}" >> ${OUTDIR}/cpg_feature_counts.tsv
done
rm ${OUTDIR}/tmp_*.gff
