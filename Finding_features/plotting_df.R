library(methylKit); library(dplyr);library(tidyr); library(ggplot2)

species <- c("BOCA", "YEYE", "REBS")
ann_dir <- "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir/"
sig_dir <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/honeycomb_filtering/individual_species/output/"
rebs_sig <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/REBS_clock/REBS/honeycomb_fin_clip/output/Merged_sig_sites.rds"
Tot <- 0.12
species <- c("YEYE", "BOCA", "REBS")
for (sp in species) {
  s <- read.table(paste0(ann_dir, sp, "_cpg_feature_annotation.tsv"), sep = "\t",
                  col.names = c("id", "features"), stringsAsFactors = FALSE)
  
  # REBS uses its own merged file; BOCA and YEYE use their species-specific files
  sig <- if (sp == "REBS") readRDS(rebs_sig) else readRDS(paste0(sig_dir, sp, "_sig_sites.rds"))
  
  m <- match(s$id, paste(sig$chr, sig$start, sep = "_"))
  s$category <- ifelse(is.na(m), "Not significant",
                       ifelse(sig$direction[m] == "positive", "Hypermethylated", "Hypomethylated"))
  d <- s %>%
    mutate(features = ifelse(features == ".", "no_feature", features)) %>%
    separate_rows(features, sep = ",") %>%
    count(features, category) %>%
    complete(features, category, fill = list(n = 0)) %>%
    group_by(features) %>%
    mutate(prop = n / sum(n), h = sum(prop[category == "Hypermethylated"]), l = sum(prop[category == "Hypomethylated"])) %>%
    ungroup() %>%
    mutate(category = factor(category, levels = c("Hypomethylated", "Not significant", "Hypermethylated")),
           disp = ifelse(category == "Not significant", Tot - h - l, prop),
           ymid = case_when(category == "Hypermethylated" ~ h / 2,
                            category == "Not significant" ~ (Tot + h - l) / 2,
                            TRUE ~ Tot - l / 2),
           label = ifelse(n > 0, scales::comma(n), ""))
  saveRDS(d, paste0(ann_dir, sp, "_plot_df.rds"))
}
