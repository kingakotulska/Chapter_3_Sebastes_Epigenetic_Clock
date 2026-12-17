#Make one for each species aligned to honeycomb genome 
 
library(methylKit)
library(dplyr)
library(tidyr)
library(ggplot2)

#######################################
sp <- "YEYE"    # <- change to sp
#######################################
library(dplyr); library(ggplot2)
out <- "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/outdir/"
drop_pattern <- "snoRNA|snRNA|rRNA|pseudogene|guide_RNA|mRNA|lnc_RNA|transcript|CDS|tRNA|C_gene_segment|V_gene_segment|gene|five_prime_UTR|three_prime_UTR"

nice <- c(promoter   = "Promoter",
          exon       = "Exon",
          intron     = "Intron",
          CpG_island = "CpG island",
          CpG_shore  = "CpG shore",
          CpG_shelf  = "CpG shelf",
          no_feature = "No feature",
          TE = "Transposable Element",
          microsatellite = "Microsatellite",
          intron = "Intron")

look <- readRDS(paste0(out, sp, "_plot_df.rds"))
unique(look$features)
d <- readRDS(paste0(out, sp, "_plot_df.rds")) %>%
  filter(!grepl(drop_pattern, features, ignore.case = TRUE)) %>%
  group_by(features) %>%
  mutate(total = sum(n), pct = 100 * n / total) %>%      # % of all sites in that feature
  ungroup() %>%
  filter(category != "Not significant") %>%
  mutate(pct = ifelse(category == "Hypomethylated", -pct, pct),   # hypo goes left
         name  = unname(ifelse(features %in% names(nice), nice[features], gsub("_", " ", features))),
         label = paste0(name, " (n=", scales::comma(total), ")")) %>%
  group_by(label) %>% mutate(net = sum(pct)) %>% ungroup()


#Bocaccio 
p <- ggplot(d, aes(x = reorder(label, net), y = pct, fill = category)) +
  geom_col() +
  geom_hline(yintercept = 0, color = "black") +
  coord_flip() +
  scale_fill_manual(values = c(Hypermethylated = "#5A7FB3", Hypomethylated = "#1D5096")) +
  scale_y_continuous(limits = c(-4, 2.5),
                     breaks = c(-5, -4, -3, -2, -1, 0,1, 2, 3, 4),
                     labels = function(x) paste0(abs(x), "%")) +
  theme_classic() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = NULL, y = "Percentage of CpG sites in feature", fill = NULL, title = "Bocaccio rockfish")

p

#yelloweye
p1 <- ggplot(d, aes(x = reorder(label, net), y = pct, fill = category)) +
  geom_col() +
  geom_hline(yintercept = 0, color = "black") +
  coord_flip() +
  scale_fill_manual(values = c(Hypermethylated = "#FFCB75", Hypomethylated = "#E4981A")) +
  scale_y_continuous(limits = c(-8, 2),
                     breaks = c(-5, -4, -3, -2, -1, 0,1, 2, 3, 4),
                     labels = function(x) paste0(abs(x), "%")) +
  theme_classic() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = NULL, y = "Percentage of CpG sites in feature", fill = NULL, title = "Yelloweye rockfish")

p1

#REBS
p2 <- ggplot(d, aes(x = reorder(label, net), y = pct, fill = category)) +
  geom_col() +
  geom_hline(yintercept = 0, color = "black") +
  coord_flip() +
  scale_fill_manual(values = c(Hypermethylated = "#EA8E8C", Hypomethylated = "#962B28")) +
  scale_y_continuous(limits = c(-6, 1.5),
                     breaks = c(-5, -4, -3, -2, -1, 0,1, 2, 3, 4),
                     labels = function(x) paste0(abs(x), "%")) +
  theme_classic() +
  theme(panel.grid.minor = element_blank()) +
  labs(x = NULL, y = "Percentage of CpG sites in feature", fill = NULL, title = "Rougheye/Blackspotted rockfish")

p2

save_out <-  "/project/ctb-grego/kinga/methylation_rockfish/gene_investigation_chap_3/git_hub_repository/Finding_features/figures/"
ggsave(paste0(save_out, sp, "_cpg_feature_proportions.pdf"), p1, width = 10, height = 6)

