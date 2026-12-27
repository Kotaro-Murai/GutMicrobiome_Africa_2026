# ==============================================================================
# Script: TableS14_annotation_coverage.R
# Author: Kotaro Murai
# Description: Add the number of proteins and the eggNOG annotation coverage (percentage
#              of proteins annotated, MGnify) to Supplementary Table 14, and compare the
#              coverage between Gastranaerophilales and other bacteria (Wilcoxon rank-sum
#              test, printed to the console).
# Input: results/tables/Supplementary_Table14_UHGG_Genomes.csv,
#        data/UHGG_species_rep_MGnify_annotation_coverage.csv
# Output: results/tables/Supplementary_Table14_UHGG_Genomes.csv
#         (adds N_Proteins and eggNOG_Coverage_Percent)
# Run after: 13_Fig4a_genome_ko_pcoa.R
# ==============================================================================

library(tidyverse)

# ==============================================================================
# 1. Add Annotation Coverage to Supplementary Table 14
# ==============================================================================
cat("Loading data...\n")

file_supp_table_14 <- "results/tables/Supplementary_Table14_UHGG_Genomes.csv"

coverage <- read_csv("data/UHGG_species_rep_MGnify_annotation_coverage.csv", show_col_types = FALSE) %>%
  select(Species_Representative = Genome, N_Proteins = N_proteins,
         eggNOG_Coverage_Percent = eggNOG_coverage)

supp_table_14 <- read_csv(file_supp_table_14, show_col_types = FALSE) %>%
  select(-any_of(c("N_Proteins", "eggNOG_Coverage_Percent"))) %>%
  left_join(coverage, by = "Species_Representative")

n_missing <- sum(is.na(supp_table_14$eggNOG_Coverage_Percent))
if(n_missing > 0) stop(sprintf("Annotation coverage missing for %d genomes. Re-run 00_fetch_mgnify_annotation_coverage.R.", n_missing))

write_csv(supp_table_14, file_supp_table_14)

# ==============================================================================
# 2. Summary Statistics & Wilcoxon Rank-Sum Test (console)
# ==============================================================================
cat("Comparing eggNOG annotation coverage...\n")

coverage_data <- supp_table_14 %>%
  mutate(Group = factor(if_else(Order %in% "Gastranaerophilales", "Gastranaerophilales", "Other Bacteria"),
                        levels = c("Gastranaerophilales", "Other Bacteria")))

summary_stats <- coverage_data %>%
  group_by(Group) %>%
  summarise(N = n(), Median = median(eggNOG_Coverage_Percent),
            Q1 = quantile(eggNOG_Coverage_Percent, 0.25), Q3 = quantile(eggNOG_Coverage_Percent, 0.75),
            .groups = "drop") %>%
  mutate(P_value = wilcox.test(eggNOG_Coverage_Percent ~ Group, data = coverage_data)$p.value)
print(summary_stats, width = Inf)

cat("Analysis complete! Supplementary Table 14 updated.\n")
