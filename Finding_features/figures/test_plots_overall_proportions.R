############################################################################
#Now we can make Figure s7 from dog epigenetic clock paper 
# This figure looks at baseline methylation, is hypomethylation only occuring becuase it starts high? \
# To determine whether age-related changes depend on a locus's typical methylation level
#compare mean DNAm level at each CpG with age-associated effect size


#Going to start with the density plot of mean % methylation for each feature
# I want to also look at mean % methylation in the first quartile of age for each species 
#Max ages: BOCA ~ 18, YEYE ~ 30, REBS ~ (147/4) = 37

#start with mean of each cpg site for each feature density plot 

#load in previous data 
library(methylKit); library(dplyr); library(tidyr); library(ggplot2)

species <- c("BOCA", "YEYE", "REBS")
sig_dir <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/honeycomb_filtering/individual_species/output/"
glm_dir <- "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/honeycomb_filtering/01_output/"
age_cutoff <- c(BOCA = 18, YEYE = 30, REBS = 37)

meth_path <- c(BOCA = paste0(glm_dir, "BOCA_honeycomb_glm_data.rds"),
               YEYE = paste0(glm_dir, "YEYE_honeycomb_glm_data.rds"),
               REBS = "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/REBS_clock/REBS/honeycomb_fin_clip/01_output/merged_honeycomb_glm_data.rds")

age_path <- c(BOCA = paste0(glm_dir, "BOCA_age_info_glm_data.rds"),
              YEYE = paste0(glm_dir, "YEYE_age_info_glm_data.rds")) 

sig_path <- c(BOCA = paste0(sig_dir, "BOCA_sig_sites.rds"),
              YEYE = paste0(sig_dir, "YEYE_sig_sites.rds"),
              REBS = "/project/ctb-grego/kinga/methylation_rockfish/R_analysis/GLM/REBS_clock/REBS/honeycomb_fin_clip/output/Merged_sig_sites.rds")

for (sp in species) {
  sig <- readRDS(sig_path[[sp]])
  sig$id <- paste(sig$chr, sig$start, sep = "_")
  sig <- sig %>% distinct(id, .keep_all = TRUE) %>% dplyr::select(id, direction)
  
  if (sp == "REBS") {
    obj <- readRDS(meth_path[[sp]])
    ci  <- obj$cpg_info
    si  <- obj$sample_info[order(obj$sample_info$sample_idx), ]
    
    ci <- ci[paste(ci$chr, ci$start, sep = "_") %in% sig$id, ]
    
    idx <- si$sample_idx
    cs  <- as.matrix(ci[, paste0("numCs", idx)])
    cov <- as.matrix(ci[, paste0("coverage", idx)])
    meth_sig <- cs / cov
    rownames(meth_sig) <- paste(ci$chr, ci$start, sep = "_")
    colnames(meth_sig) <- si$sample_name
    
    age <- si$age                     
  } else {
    all_sites <- readRDS(meth_path[[sp]])
    meth <- methylKit:::percMethylation(all_sites) / 100
    pos  <- methylKit::getData(all_sites)
    rownames(meth) <- paste(pos$chr, pos$start, sep = "_")
    
    age_df <- readRDS(age_path[[sp]])
    age <- age_df$Age_years[match(all_sites@sample.ids, age_df$Sample_Name)]
    
    meth_sig <- meth[rownames(meth) %in% sig$id, , drop = FALSE]
  }
  
  stopifnot(length(age) == ncol(meth_sig), !anyNA(age))
  
  young <- which(age <= age_cutoff[[sp]])
  message(sp, ": ", length(young), " of ", length(age), " samples kept (age <= ", age_cutoff[[sp]], ")")
  
  df <- data.frame(
    id      = rownames(meth_sig),
    all     = rowMeans(meth_sig, na.rm = TRUE),
    young   = rowMeans(meth_sig[, young, drop = FALSE], na.rm = TRUE),
    n_young = rowSums(!is.na(meth_sig[, young, drop = FALSE]))
  ) %>%
    left_join(sig, by = "id") %>%
    mutate(species = sp,
           young = young * 100,
           all   = all * 100)
  
  assign(paste0(sp, "_mean_df"), df)
}
#Finished with 41 BOCA samples, 29 YEYE samples, 20 REBS samples 
head(BOCA_mean_df)
#Now density plot 
mean_long <- bind_rows(BOCA_mean_df, YEYE_mean_df, REBS_mean_df) %>%
  filter(!is.na(young), is.finite(young))      # drop sites with no young data

ann_dir <- "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir/"

# stack species
mean_long <- bind_rows(BOCA_mean_df, YEYE_mean_df, REBS_mean_df) 

# read annotation for each species and stack
ann_all <- bind_rows(lapply(species, function(sp) {
  read.table(paste0(ann_dir, sp, "_cpg_feature_annotation.tsv"),
             sep = "\t", col.names = c("id", "features"),
             stringsAsFactors = FALSE) %>%
    mutate(species = sp)
}))

# keep only the features you I, with nice labels
keep <- c(promoter = "Promoter", exon = "Exon", intron = "Intron",
          CpG_island = "CpG island", CpG_shore = "CpG shore",
          CpG_shelf = "CpG shelf", no_feature = "No feature")

plot_df <- mean_long %>%
  inner_join(ann_all, by = c("id", "species")) %>%
  mutate(features = ifelse(features == ".", "no_feature", features)) %>%
  separate_rows(features, sep = ",") %>%       # one row per site per feature
  filter(features %in% names(keep)) %>%
  mutate(feature = factor(keep[features], levels = keep))

# check how many sites per feature per species
plot_df %>% count(species, feature) %>% tidyr::pivot_wider(names_from = species, values_from = n)

ggplot(plot_df, aes(x = young, color = species, fill = species)) +
  geom_density(alpha = 0.2) +
  facet_wrap(~ feature, scales = "free_y") +
  labs(x = "Mean % methylation per CpG site (young samples)",
       y = "Density", color = NULL, fill = NULL) +
  theme_minimal()

ggplot(plot_df, aes(x = all, color = species, fill = species)) +
  geom_density(alpha = 0.2) +
  facet_wrap(~ feature, scales = "free_y") +
  labs(x = "Mean % methylation per CpG site (all samples)",
       y = "Density", color = NULL, fill = NULL) +
  theme_minimal()





###################################
#try 
#Part 1 

ann_dir <- "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir/"
keep <- c("promoter","exon","intron","CpG_island","CpG_shore","CpG_shelf")

enrich_one <- function(sp) {
  ann <- read.table(paste0(ann_dir, sp, "_cpg_feature_annotation.tsv"),
                    sep = "\t", col.names = c("id","features"), stringsAsFactors = FALSE)
  sig <- get(paste0(sp, "_mean_df")) %>%
    filter(!is.na(direction)) %>%
    dplyr:::select(id, direction)
  d <- inner_join(sig, ann, by = "id") %>%
    separate_rows(features, sep = ",")
  
  n_hyper <- sum(sig$direction == "positive")
  n_hypo  <- sum(sig$direction == "negative")
  
  lapply(keep, function(f) {
    in_f <- d %>% filter(features == f)
    a <- sum(in_f$direction == "positive")   # hyper in feature
    b <- sum(in_f$direction == "negative")   # hypo in feature
    c <- n_hyper - a                         # hyper outside feature
    dd <- n_hypo - b                         # hypo outside feature
    ft <- fisher.test(matrix(c(a, c, b, dd), 2))
    data.frame(species = sp, feature = f, hyper_in = a, hypo_in = b,
               OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
               p = ft$p.value)
  }) %>% bind_rows()
}

enrich <- bind_rows(lapply(species, enrich_one)) %>%
  group_by(species) %>%
  mutate(FDR = p.adjust(p, method = "BH")) %>%
  ungroup()
enrich


#Part 2 
fast_slope <- function(meth, age) {
  ok <- !is.na(meth)
  m0 <- meth; m0[!ok] <- 0
  n   <- rowSums(ok)
  Sx  <- as.vector(ok %*% age)
  Sxx <- as.vector(ok %*% age^2)
  Sy  <- rowSums(m0)
  Sxy <- as.vector(m0 %*% age)
  slope <- (Sxy - Sx * Sy / n) / (Sxx - Sx^2 / n)
  data.frame(slope = slope * 100,            # % methylation per year
             mean_meth = (Sy / n) * 100,
             n = n)
}

all_list <- list()

for (sp in species) {
  
  if (sp == "REBS") {
    obj <- readRDS(meth_path[[sp]])
    ci  <- obj$cpg_info
    si  <- obj$sample_info[order(obj$sample_info$sample_idx), ]
    idx <- si$sample_idx
    age <- si$age
    
    # process in chunks, because 4.7M rows x 49 samples is large
    chunks <- split(seq_len(nrow(ci)), ceiling(seq_len(nrow(ci)) / 500000))
    res <- lapply(chunks, function(rows) {
      cs  <- as.matrix(ci[rows, paste0("numCs", idx)])
      cov <- as.matrix(ci[rows, paste0("coverage", idx)])
      cov[cov == 0] <- NA
      m <- cs / cov
      out <- fast_slope(m, age)
      out$id <- paste(ci$chr[rows], ci$start[rows], sep = "_")
      out
    })
    df <- bind_rows(res)
    rm(obj, ci)
    
  } else {
    all_sites <- readRDS(meth_path[[sp]])
    meth <- methylKit:::percMethylation(all_sites) / 100
    pos  <- methylKit::getData(all_sites)
    
    age_df <- readRDS(age_path[[sp]])
    age <- age_df$Age_years[match(all_sites@sample.ids, age_df$Sample_Name)]
    stopifnot(length(age) == ncol(meth), !anyNA(age))
    
    df <- fast_slope(meth, age)
    df$id <- paste(pos$chr, pos$start, sep = "_")
  }
  
  df$species <- sp
  all_list[[sp]] <- df
  message(sp, ": ", nrow(df), " sites")
}

all_df <- bind_rows(all_list)

# all_df: id, species, slope, mean_meth, n  (all sites, from fast_slope)
cor_df <- all_df %>%
  filter(n >= 10, is.finite(slope)) %>%
  inner_join(ann_all, by = c("id","species")) %>%
  separate_rows(features, sep = ",") %>%
  filter(features %in% keep) %>%
  group_by(species, features) %>%
  summarise(r = cor(mean_meth, slope),
            lo = cor.test(mean_meth, slope)$conf.int[1],
            hi = cor.test(mean_meth, slope)$conf.int[2],
            n_sites = n(), .groups = "drop")

overall <- all_df %>% filter(n >= 10, is.finite(slope)) %>%
  group_by(species) %>% summarise(r = cor(mean_meth, slope))

ggplot(cor_df, aes(features, r, color = species)) +
  geom_point(position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, position = position_dodge(0.5)) +
  geom_hline(data = overall, aes(yintercept = r, color = species), linetype = 3) +
  theme_minimal()


