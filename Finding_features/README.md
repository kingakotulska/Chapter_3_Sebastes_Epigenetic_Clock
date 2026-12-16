Scripts are in order of 1 through 8

	1. Sorts significant CpGs and finds genes close to CpGs 
		
		Files: species_sig_cpgs_sorted.bed
		       cpgs_nearest_gene_species.tsv 

	2. Optional step that idnetifes untraslated regions (UTRs) across genome from reference genome 
		
		Files: reference.gff3

	3. Sorts CpGs into features, overlapping features are counted multiple times for a singular CpG
	
		Files: features.gff
		       cpg_feature_counts.tsv

	4. Used genometools/1.6.5 command to identify introns (final file now has UTRs and introns)

		Files: features_with_introns.gff

	5. Identify CpG islands through Taki and Jones method
		Command: python 5_cpg_islands_tj.py --fasta /reference.fa --gff features_with_introns.gff --out outdir/ --procs 8
		Files: 

	6. Combines all features wanted. Adds promotors 2kb upstream of TSS, CpG shores (2kp surrounding island), and CpG shelves (2kbp surrounding shores). 
	   Added transposible elements locations were previously identified by Peters Lab

		Files: all_features.bed (all features combined)

	7. Lable every CpG with genomic features and prepare dataframe for plotting 

		Files: species_cpg_feature_annotation.tsv
