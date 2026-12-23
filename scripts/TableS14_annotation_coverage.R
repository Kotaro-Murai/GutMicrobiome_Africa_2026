# ==============================================================================
# Script: TableS14_annotation_coverage.R
# Author: Kotaro Murai
# Description: eggNOG annotation coverage (percentage of proteins annotated, MGnify)
#              of the UHGG bacterial species representatives, comparing Gastranaerophilales
#              with other bacteria (Wilcoxon rank-sum test, printed to the console).
# Input: data/UHGG_species_rep_MGnify_annotation_coverage.csv
#        data/genomes-all_metadata.tsv.gz, data/genome_ko_matrix_species_rep_uhgg.csv.gz
# Output: results/tables/Supplementary_Table_Annotation_Coverage.csv
# ==============================================================================

library(tidyverse)
library(data.table)

# Create output directories if they do not exist
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 1. Load Data & Define Groups (as in 14_Fig4bc_functional_enrichment.R)
# ==============================================================================
cat("Loading data...\n")

coverage <- read_csv("data/UHGG_species_rep_MGnify_annotation_coverage.csv", show_col_types = FALSE)

ko_genomes <- fread("data/genome_ko_matrix_species_rep_uhgg.csv.gz", select = 1)[[1]]

# Same genome set as 13 / 14 (bacterial genomes in the KO matrix)
uhgg_rep <- read_tsv("data/genomes-all_metadata.tsv.gz", show_col_types = FALSE) %>%
  filter(Genome == Species_rep, str_detect(Lineage, "d__Bacteria"),
         Genome %in% ko_genomes)

coverage_data <- uhgg_rep %>%
  mutate(
    Phylum  = str_remove(str_extract(Lineage, "p__[^;]+"), "p__"),
    Class   = str_remove(str_extract(Lineage, "c__[^;]+"), "c__"),
    Order   = str_remove(str_extract(Lineage, "o__[^;]+"), "o__"),
    Family  = str_remove(str_extract(Lineage, "f__[^;]+"), "f__"),
    Genus   = str_remove(str_extract(Lineage, "g__[^;]+"), "g__"),
    Species = str_remove(str_extract(Lineage, "s__[^;]+"), "s__"),
    Group = factor(if_else(str_detect(Lineage, "o__Gastranaerophilales"), "Gastranaerophilales", "Other Bacteria"),
                   levels = c("Gastranaerophilales", "Other Bacteria"))
  ) %>%
  left_join(coverage, by = "Genome")

n_missing <- sum(is.na(coverage_data$eggNOG_coverage))
if(n_missing > 0) stop(sprintf("Annotation coverage missing for %d genomes. Re-run 00_fetch_mgnify_annotation_coverage.R.", n_missing))

# ==============================================================================
# 2. Summary Statistics & Wilcoxon Rank-Sum Test (console)
# ==============================================================================
cat("Comparing eggNOG annotation coverage...\n")

summary_stats <- coverage_data %>%
  group_by(Group) %>%
  summarise(N = n(), Median = median(eggNOG_coverage),
            Q1 = quantile(eggNOG_coverage, 0.25), Q3 = quantile(eggNOG_coverage, 0.75),
            .groups = "drop") %>%
  mutate(P_value = wilcox.test(eggNOG_coverage ~ Group, data = coverage_data)$p.value)
print(summary_stats, width = Inf)

# ==============================================================================
# 3. Export
# ==============================================================================
write_csv(
  coverage_data %>%
    select(Species_Representative = Genome, Group, N_proteins,
           eggNOG_Coverage_Percent = eggNOG_coverage) %>%
    arrange(Group, Species_Representative),
  "results/tables/Supplementary_Table_Annotation_Coverage.csv"
)

cat("Analysis complete! Outputs saved to results/ directory.\n")
