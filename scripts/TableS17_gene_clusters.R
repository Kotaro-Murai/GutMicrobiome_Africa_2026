# ==============================================================================
# Script: TableS17_gene_clusters.R
# Description: Biosynthetic (antiSMASH 8.0.4) and primary metabolic (gutSMASH 2.0.1)
#              gene clusters of the UHGG bacterial species representatives:
#              Gastranaerophilales vs other bacteria (two-sided Fisher's exact test, BH;
#              FDR < 0.05 and |prevalence difference| > 0.3) (Supplementary Table 17).
# Input: data/uhgg_gene_cluster_presence.tsv
#        data/genomes-all_metadata.tsv.gz, data/genome_ko_matrix_species_rep_uhgg.csv.gz
# Output: results/tables/Supplementary_Table17_BGC_MGC.csv
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Input files
file_uhgg_meta   <- "data/genomes-all_metadata.tsv.gz"
file_ko_matrix   <- "data/genome_ko_matrix_species_rep_uhgg.csv.gz"  # defines the genome set
file_features    <- "data/uhgg_gene_cluster_presence.tsv"

# Parameters (thresholds identical to Figure 4, 14_Fig4bc_functional_enrichment.R)
TARGET_ORDER         <- "o__Gastranaerophilales"
MIN_GENOMES_TEST     <- 5     # test cluster types detected in >= 5 genomes
SIG_THRESHOLD_Q      <- 0.05
SIG_THRESHOLD_DIFF   <- 0.3

Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)

# ==============================================================================
# 1. Load metadata and cluster tables
# ==============================================================================
cat("=== Step 1: Loading data ===\n")

# Same genome set as Figure 4: bacterial genomes present in the KO matrix (n = 4,714)
ko_genomes <- data.table::fread(file_ko_matrix, select = 1)[[1]]

bact <- read_tsv(file_uhgg_meta, show_col_types = FALSE) %>%
  filter(Genome == Species_rep, str_detect(Lineage, "d__Bacteria"), Genome %in% ko_genomes) %>%
  transmute(Genome, Group = if_else(str_detect(Lineage, TARGET_ORDER), "Gastranaerophilales", "Other Bacteria"))

smash_features <- read_tsv(file_features, show_col_types = FALSE)

cat(sprintf("Bacterial genomes: %d (Gastranaerophilales %d, Other %d)\n",
            nrow(bact), sum(bact$Group == "Gastranaerophilales"),
            sum(bact$Group == "Other Bacteria")))

# ==============================================================================
# 2. Presence/absence of cluster types
# ==============================================================================
cat("=== Step 2: Cluster-type presence ===\n")

# gutSMASH protocluster_category holds candidate-cluster kinds (single /
# neighbouring / chemical_hybrid / interleaved), not functional classes -> dropped.
feature_sets <- tribble(
  ~Tool,       ~Feature_level,            ~Feature_Set,
  "antiSMASH", "product",                 "antiSMASH product (BGC)",
  "antiSMASH", "protocluster_category",   "antiSMASH category (BGC)",
  "gutSMASH",  "product",                 "gutSMASH product (MGC)"
)

presence_long <- smash_features %>%
  filter(Regions_with_feature > 0, Genome %in% bact$Genome) %>%
  inner_join(feature_sets, by = c("Tool", "Feature_level")) %>%
  distinct(Genome, Feature_Set, Feature)

# ==============================================================================
# 3. Fisher's exact test (Gastranaerophilales vs Other Bacteria)
# ==============================================================================
cat("=== Step 3: Fisher's exact tests ===\n")

run_fisher <- function(genomes) {
  n_g <- sum(genomes$Group == "Gastranaerophilales")
  n_o <- sum(genomes$Group == "Other Bacteria")
  presence_long %>%
    inner_join(genomes %>% select(Genome, Group), by = "Genome") %>%
    count(Feature_Set, Feature, Group) %>%
    complete(nesting(Feature_Set, Feature),
             Group = c("Gastranaerophilales", "Other Bacteria"), fill = list(n = 0L)) %>%
    pivot_wider(names_from = Group, values_from = n) %>%
    rename(n_Gastra = Gastranaerophilales, n_Other = `Other Bacteria`) %>%
    filter(n_Gastra + n_Other >= MIN_GENOMES_TEST) %>%
    rowwise() %>%
    mutate(ft = list(fisher.test(matrix(c(n_Gastra, n_Other,
                                          n_g - n_Gastra, n_o - n_Other), nrow = 2)))) %>%
    mutate(
      Odds_Ratio = unname(ft$estimate),
      OR_Conf_Low = ft$conf.int[1],
      OR_Conf_High = ft$conf.int[2],
      P_value = ft$p.value
    ) %>%
    ungroup() %>%
    select(-ft) %>%
    group_by(Feature_Set) %>%
    mutate(FDR = p.adjust(P_value, method = "BH")) %>%
    ungroup() %>%
    mutate(
      Prevalence_Gastranaerophilales = n_Gastra / n_g,
      Prevalence_Other_Bacteria = n_Other / n_o,
      Prevalence_Difference = Prevalence_Gastranaerophilales - Prevalence_Other_Bacteria,
      Direction = case_when(
        FDR < SIG_THRESHOLD_Q & Prevalence_Difference >  SIG_THRESHOLD_DIFF ~ "Enriched",
        FDR < SIG_THRESHOLD_Q & Prevalence_Difference < -SIG_THRESHOLD_DIFF ~ "Depleted",
        TRUE ~ "Not significant"
      )
    ) %>%
    select(Feature_Set, Cluster_Type = Feature,
           N_Genomes_Gastranaerophilales = n_Gastra, N_Genomes_Other_Bacteria = n_Other,
           Prevalence_Gastranaerophilales, Prevalence_Other_Bacteria,
           Prevalence_Difference, Odds_Ratio, OR_Conf_Low, OR_Conf_High,
           P_value, FDR, Direction)
}

fisher_res <- run_fisher(bact) %>%
  arrange(Feature_Set, FDR, desc(Prevalence_Difference))

write_csv(fisher_res, "results/tables/Supplementary_Table17_BGC_MGC.csv", na = "")

fisher_res %>%
  filter(Direction != "Not significant") %>%
  select(Feature_Set, Cluster_Type, Prevalence_Gastranaerophilales,
         Prevalence_Other_Bacteria, FDR, Direction) %>%
  mutate(across(where(is.double), ~ signif(.x, 2))) %>%
  print(n = Inf, width = Inf)

cat("Done. Results are in Supplementary Table 17.\n")
