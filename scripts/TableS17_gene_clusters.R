# ==============================================================================
# Script: TableS17_gene_clusters.R
# Description: Biosynthetic (antiSMASH 8.0.4) and primary metabolic (gutSMASH 2.0.1)
#              gene clusters of the UHGG bacterial species representatives:
#              Gastranaerophilales vs other bacteria (two-sided Fisher's exact test, BH;
#              FDR < 0.05 and |prevalence difference| > 0.3) (Supplementary Table 17).
# Input: data/cluster_mining/genome_summary_for_local.tsv
#        data/cluster_mining/genome_feature_presence_for_local.tsv
#        data/genomes-all_metadata.tsv.gz, data/genome_ko_matrix_species_rep_uhgg.csv.gz
# Output: results/tables/Supplementary_Table17_BGC_MGC.csv
#         results/tables/Supplementary_Table_UHGG_BGC_MGC_Genome_Summary.csv
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Input files
dir_smash        <- "data/cluster_mining"
file_uhgg_meta   <- "data/genomes-all_metadata.tsv.gz"
file_ko_matrix   <- "data/genome_ko_matrix_species_rep_uhgg.csv.gz"  # defines the genome set
file_summary     <- file.path(dir_smash, "genome_summary_for_local.tsv")
file_features    <- file.path(dir_smash, "genome_feature_presence_for_local.tsv")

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

uhgg_rep <- read_tsv(file_uhgg_meta, show_col_types = FALSE) %>%
  filter(Genome == Species_rep) %>%
  mutate(
    Domain  = str_remove(str_extract(Lineage, "d__[^;]*"), "d__"),
    Phylum  = str_remove(str_extract(Lineage, "p__[^;]*"), "p__"),
    Class   = str_remove(str_extract(Lineage, "c__[^;]*"), "c__"),
    Order   = str_remove(str_extract(Lineage, "o__[^;]*"), "o__"),
    Family  = str_remove(str_extract(Lineage, "f__[^;]*"), "f__"),
    Genus   = str_remove(str_extract(Lineage, "g__[^;]*"), "g__"),
    Species = str_remove(str_extract(Lineage, "s__[^;]*"), "s__"),
    Group   = if_else(coalesce(Order == str_remove(TARGET_ORDER, "o__"), FALSE),
                      "Gastranaerophilales", "Other Bacteria")
  )

smash_summary <- read_tsv(file_summary, show_col_types = FALSE)
smash_features <- read_tsv(file_features, show_col_types = FALSE)

# Figure 4 analyses use the bacterial genomes present in the KO matrix (n = 4,714)
ko_genomes <- data.table::fread(file_ko_matrix, select = 1)[[1]]

stopifnot(
  nrow(smash_summary) == nrow(uhgg_rep),
  all(smash_summary$Genome %in% uhgg_rep$Genome),
  all(smash_summary$antiSMASH_status == "OK"),
  all(smash_summary$gutSMASH_status %in% c("OK", "OK_ZERO_GBK_REGIONS"))
)

# ==============================================================================
# 2. Genome-level summary
# ==============================================================================
cat("=== Step 2: Genome-level BGC/MGC summary ===\n")

genome_summary <- uhgg_rep %>%
  select(Genome, Domain, Phylum, Class, Order, Family, Genus, Species, Group,
         Genome_type, Length, N_contigs, N50, Completeness, Contamination) %>%
  inner_join(smash_summary, by = "Genome") %>%
  transmute(
    Genome, Domain, Phylum, Class, Order, Family, Genus, Species,
    Group = if_else(Domain == "Bacteria", Group, NA_character_),
    Genome_type, Genome_length_bp = Length, N_contigs, N50,
    Completeness, Contamination,
    antiSMASH_version,
    antiSMASH_n_regions, antiSMASH_n_protoclusters,
    antiSMASH_products, antiSMASH_categories = antiSMASH_protocluster_categories,
    gutSMASH_version,
    gutSMASH_n_regions, gutSMASH_products,
    Flag_antiSMASH_region_GBK_mismatch = antiSMASH_region_gbk_count_matches != 1,
    Flag_gutSMASH_no_region_GBK = gutSMASH_status == "OK_ZERO_GBK_REGIONS",
    In_KO_matrix = Genome %in% ko_genomes,
    Included_in_comparison = Domain == "Bacteria" & In_KO_matrix
  ) %>%
  arrange(Domain, Phylum, Class, Order, Family, Genus, Species)

write_csv(genome_summary, "results/tables/Supplementary_Table_UHGG_BGC_MGC_Genome_Summary.csv",
          na = "")

bact <- genome_summary %>% filter(Included_in_comparison)
cat(sprintf("Bacterial genomes: %d (Gastranaerophilales %d, Other %d)\n",
            nrow(bact), sum(bact$Group == "Gastranaerophilales"),
            sum(bact$Group == "Other Bacteria")))

# Genome quality / cluster counts by group (values cited in the text)
bact %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    median_contigs = median(N_contigs),
    median_N50_kb = median(N50) / 1e3,
    median_antiSMASH_regions = median(antiSMASH_n_regions),
    median_gutSMASH_regions = median(gutSMASH_n_regions)
  ) %>%
  print(width = Inf)

# ==============================================================================
# 3. Presence/absence of cluster types
# ==============================================================================
cat("=== Step 3: Cluster-type presence ===\n")

# gutSMASH protocluster_category holds candidate-cluster kinds (single /
# neighbouring / chemical_hybrid / interleaved), not functional classes -> dropped.
feature_sets <- tribble(
  ~Tool,       ~Feature_level,            ~Feature_set,
  "antiSMASH", "product",                 "antiSMASH product (BGC)",
  "antiSMASH", "protocluster_category",   "antiSMASH category (BGC)",
  "gutSMASH",  "product",                 "gutSMASH product (MGC)"
)

presence_long <- smash_features %>%
  filter(Regions_with_feature > 0, Genome %in% bact$Genome) %>%
  inner_join(feature_sets, by = c("Tool", "Feature_level")) %>%
  distinct(Genome, Feature_set, Feature)

# ==============================================================================
# 4. Fisher's exact test (Gastranaerophilales vs Other Bacteria)
# ==============================================================================
cat("=== Step 4: Fisher's exact tests ===\n")

run_fisher <- function(genomes) {
  n_g <- sum(genomes$Group == "Gastranaerophilales")
  n_o <- sum(genomes$Group == "Other Bacteria")
  presence_long %>%
    inner_join(genomes %>% select(Genome, Group), by = "Genome") %>%
    count(Feature_set, Feature, Group) %>%
    complete(nesting(Feature_set, Feature),
             Group = c("Gastranaerophilales", "Other Bacteria"), fill = list(n = 0L)) %>%
    pivot_wider(names_from = Group, values_from = n) %>%
    rename(n_Gastra = Gastranaerophilales, n_Other = `Other Bacteria`) %>%
    filter(n_Gastra + n_Other >= MIN_GENOMES_TEST) %>%
    rowwise() %>%
    mutate(ft = list(fisher.test(matrix(c(n_Gastra, n_Other,
                                          n_g - n_Gastra, n_o - n_Other), nrow = 2)))) %>%
    mutate(
      Odds_ratio = unname(ft$estimate),
      OR_CI_low  = ft$conf.int[1],
      OR_CI_high = ft$conf.int[2],
      P_value    = ft$p.value
    ) %>%
    ungroup() %>%
    select(-ft) %>%
    group_by(Feature_set) %>%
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
    select(Feature_set, Cluster_type = Feature,
           Genomes_with_type_Gastra = n_Gastra, Genomes_with_type_Other = n_Other,
           Prevalence_Gastranaerophilales, Prevalence_Other_Bacteria,
           Prevalence_Difference, Odds_ratio, OR_CI_low, OR_CI_high,
           P_value, FDR, Direction)
}

fisher_res <- run_fisher(bact) %>%
  arrange(Feature_set, FDR, desc(Prevalence_Difference))

write_csv(fisher_res, "results/tables/Supplementary_Table17_BGC_MGC.csv", na = "")

fisher_res %>%
  filter(Direction != "Not significant") %>%
  select(Feature_set, Cluster_type, Prevalence_Gastranaerophilales,
         Prevalence_Other_Bacteria, FDR, Direction) %>%
  mutate(across(where(is.double), ~ signif(.x, 2))) %>%
  print(n = Inf, width = Inf)

cat("Done. Results are in Supplementary Table 17.\n")
