
library(methylKit)

glm_dir <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/honeycomb_filtering/01_output/"
rebs <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/REBS_clock/REBS/honeycomb_fin_clip/01_output/merged_honeycomb_glm_data.rds"
out <- "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/cpg_islands/identifying_features/"

for (sp in c("BOCA", "YEYE", "REBS")) {
  if (sp == "REBS") {
    pos <- readRDS(rebs)$cpg_info
  } else {
    pos <- methylKit::getData(readRDS(paste0(glm_dir, sp, "_honeycomb_glm_data.rds")))
  }
  p <- as.integer(pos$start)
  bed <- data.frame(chr = pos$chr, start = p - 1L, end = p,
                    id = paste(pos$chr, p, sep = "_"))
  write.table(bed, paste0(out, sp, "_all_cpgs.bed"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
