# ==============================================================================
# Script: TableS06_species_prevalence.R
# Author: Kotaro Murai
# Description: Prevalence and abundance of each Gastranaerophilales species in the
#              metagenomes, overall and by population group, region and country
#              (Supplementary Table 6). mOTUs with a GTDB species are aggregated by species;
#              the others are kept as single mOTUs. The first row is the order total
#              (as in Figure 3a). Detection: relative abundance > 0.01%.
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
# Output: results/tables/Supplementary_Table06_Species_Prevalence.csv (prevalence, wide)
#         results/tables/Supplementary_Table_Gastranaerophilales_Species_Prevalence_Long.csv
#         (all statistics, long)
# ==============================================================================


# ==============================================================================
# 0. Libraries & Configuration
# ==============================================================================

library(tidyverse)
library(data.table)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

ABUNDANCE_THRESHOLD <- 0.0001
MIN_SAMPLES_REGION  <- 10
MIN_SAMPLES_COUNTRY <- 10

TARGET_TAXON <- "o__Gastranaerophilales"
ORDER_LABEL  <- "Gastranaerophilales (order total)"


# ==============================================================================
# 1. Load Data
# ==============================================================================

cat("Loading Metalog data...\n")

species_data <- fread(
  "data/metalog_motus3_processed.tsv.gz",
  showProgress = FALSE
) %>%
  column_to_rownames(var = "rowname")

metadata <- fread("data/metadata_with_groups_processed.tsv.gz") %>%
  as.data.frame()

taxa_data <- fread("data/mOTUs_3.0.0_GTDB_tax.tsv.gz") %>%
  as.data.frame()

if (!"id" %in% colnames(taxa_data)) colnames(taxa_data)[1] <- "id"


# ==============================================================================
# 2. Define taxonomic units within Gastranaerophilales
# ==============================================================================

cat("Mapping mOTUs to GTDB taxonomy...\n")

target_mapping <- tibble(original_col = colnames(species_data)) %>%
  mutate(id = str_extract(original_col, "(?<=\\[)[^\\[\\]]+(?=\\]$)")) %>%
  left_join(taxa_data, by = "id") %>%
  filter(order == TARGET_TAXON)

if (nrow(target_mapping) == 0) stop("Gastranaerophilales not found in Metalog data!")

target_mapping <- target_mapping %>%
  mutate(
    Species_Annotated = !str_detect(species, "^(Not_annotated|Incongruent)"),
    GTDB_Genus  = str_remove(genus, "^g__"),
    GTDB_Family = str_remove(family, "^f__"),
    # Unannotated mOTUs are not merged, even if they share the same label
    Taxon = if_else(
      Species_Annotated,
      str_remove(species, "^s__"),
      paste0(species, " ", id)
    )
  )

cat("Gastranaerophilales mOTUs:", nrow(target_mapping), "\n")
cat("  with GTDB species:", sum(target_mapping$Species_Annotated),
    "(", n_distinct(target_mapping$Taxon[target_mapping$Species_Annotated]), "species )\n")
cat("  without GTDB species:", sum(!target_mapping$Species_Annotated), "\n")

unit_annotation <- target_mapping %>%
  group_by(Taxon) %>%
  summarise(
    Unit_Type = if_else(all(Species_Annotated), "GTDB species", "Unannotated mOTU"),
    GTDB_Family = paste(sort(unique(GTDB_Family)), collapse = "; "),
    GTDB_Genus  = paste(sort(unique(GTDB_Genus)), collapse = "; "),
    mOTU_IDs    = paste(sort(unique(id)), collapse = "; "),
    mOTU_Names  = paste(sort(unique(str_remove(original_col, " \\[[^\\[]*\\]$"))), collapse = "; "),
    Number_of_mOTUs = n_distinct(id),
    .groups = "drop"
  ) %>%
  bind_rows(
    tibble(
      Taxon = ORDER_LABEL,
      Unit_Type = "Order",
      Number_of_mOTUs = nrow(target_mapping)
    )
  )


# ==============================================================================
# 3. Relative abundance per unit (long format)
# ==============================================================================

cat("Aggregating abundance per taxonomic unit...\n")

unit_col_list <- c(
  split(target_mapping$original_col, target_mapping$Taxon),
  setNames(list(target_mapping$original_col), ORDER_LABEL)
)

unit_abundance_long <- imap_dfr(unit_col_list, function(cols, taxon_name) {
  tibble(
    sample_alias = rownames(species_data),
    Taxon = taxon_name,
    Relative_Abundance = rowSums(species_data[, cols, drop = FALSE], na.rm = TRUE)
  )
})

rm(species_data); gc()


# ==============================================================================
# 4. Define strata
# ==============================================================================

metadata_use <- metadata %>%
  distinct(sample_alias, .keep_all = TRUE) %>%
  semi_join(unit_abundance_long %>% distinct(sample_alias), by = "sample_alias")

cat("Samples used:", nrow(metadata_use), "\n")

valid_regions <- metadata_use %>%
  filter(!is.na(region), region != "") %>%
  count(region) %>%
  filter(n >= MIN_SAMPLES_REGION) %>%
  pull(region)

valid_countries <- metadata_use %>%
  filter(!is.na(country), country != "") %>%
  count(country) %>%
  filter(n >= MIN_SAMPLES_COUNTRY) %>%
  pull(country)

cat("Regions:", length(valid_regions), " Countries (>=", MIN_SAMPLES_COUNTRY,
    "samples):", length(valid_countries), "\n")

sample_strata <- bind_rows(
  metadata_use %>%
    transmute(sample_alias, Stratum_Type = "Overall", Stratum = "Overall", Region = NA_character_),

  metadata_use %>%
    filter(!is.na(Analysis_Group)) %>%
    transmute(
      sample_alias,
      Stratum_Type = "Analysis_Group",
      Stratum = Analysis_Group,
      Region = NA_character_
    ),

  metadata_use %>%
    filter(region %in% valid_regions) %>%
    transmute(sample_alias, Stratum_Type = "Region", Stratum = region, Region = region),

  metadata_use %>%
    filter(country %in% valid_countries) %>%
    transmute(sample_alias, Stratum_Type = "Country", Stratum = country, Region = region)
)


# ==============================================================================
# 5. Statistics per unit x stratum
# ==============================================================================

cat("Calculating statistics...\n")

unit_stats_long <- as.data.table(unit_abundance_long)[
  as.data.table(sample_strata), on = "sample_alias", allow.cartesian = TRUE
][
  , .(
    Total_Samples    = .N,
    Positive_Samples = sum(Relative_Abundance > ABUNDANCE_THRESHOLD),
    Mean_Relative_Abundance = mean(Relative_Abundance),
    Median_Relative_Abundance_in_Positives =
      if (any(Relative_Abundance > ABUNDANCE_THRESHOLD))
        median(Relative_Abundance[Relative_Abundance > ABUNDANCE_THRESHOLD])
      else NA_real_
  ),
  by = .(Taxon, Stratum_Type, Stratum, Region)
] %>%
  as_tibble() %>%
  mutate(Prevalence_Percentage = Positive_Samples / Total_Samples * 100)


# ==============================================================================
# 6. Ordering of rows (units) and strata
# ==============================================================================

# Units: order total first, then by overall prevalence
unit_order <- unit_stats_long %>%
  filter(Stratum_Type == "Overall") %>%
  left_join(unit_annotation %>% select(Taxon, Unit_Type), by = "Taxon") %>%
  arrange(Unit_Type != "Order", desc(Prevalence_Percentage), Taxon) %>%
  pull(Taxon)

# Regions: by order-level prevalence (as in Figure 3a bar plot)
order_stats <- unit_stats_long %>% filter(Taxon == ORDER_LABEL)

region_order <- order_stats %>%
  filter(Stratum_Type == "Region") %>%
  arrange(desc(Prevalence_Percentage)) %>%
  pull(Stratum)

# Countries: grouped by region, then by order-level prevalence
country_order <- order_stats %>%
  filter(Stratum_Type == "Country") %>%
  mutate(Region = factor(Region, levels = region_order)) %>%
  arrange(Region, desc(Prevalence_Percentage), Stratum) %>%
  pull(Stratum)

stratum_levels <- c(
  "Overall",
  paste0("Analysis_Group: ",
         c("Sub-Saharan Africa", "Other Non-Industrialized", "Industrialized")),
  paste0("Region: ", region_order),
  paste0("Country: ", country_order)
)

unit_stats_long <- unit_stats_long %>%
  mutate(
    Stratum_Label = if_else(Stratum_Type == "Overall", "Overall",
                            paste0(Stratum_Type, ": ", Stratum)),
    Stratum_Label = factor(Stratum_Label, levels = stratum_levels),
    Taxon = factor(Taxon, levels = unit_order)
  ) %>%
  arrange(Taxon, Stratum_Label)


# ==============================================================================
# 7. Export long-format table (all statistics)
# ==============================================================================

cat("Exporting tables...\n")

species_stats_long_export <- unit_stats_long %>%
  left_join(unit_annotation, by = c("Taxon")) %>%
  transmute(
    Taxon = as.character(Taxon),
    Unit_Type, GTDB_Family, GTDB_Genus, mOTU_IDs, mOTU_Names, Number_of_mOTUs,
    Stratum_Type, Stratum, Region,
    Total_Samples, Positive_Samples,
    Prevalence_Percentage = round(Prevalence_Percentage, 2),
    Mean_Relative_Abundance = signif(Mean_Relative_Abundance, 4),
    Median_Relative_Abundance_in_Positives = signif(Median_Relative_Abundance_in_Positives, 4)
  )

write_csv(
  species_stats_long_export,
  "results/tables/Supplementary_Table_Gastranaerophilales_Species_Prevalence_Long.csv"
)


# ==============================================================================
# 8. Export wide table (Supplementary Table 6)
#    Cell format: "Prevalence% (positive/total)"
# ==============================================================================

species_prevalence_wide <- unit_stats_long %>%
  mutate(
    Prevalence_Display = sprintf("%.1f%% (%d/%d)",
                                 Prevalence_Percentage, Positive_Samples, Total_Samples)
  ) %>%
  select(Taxon, Stratum_Label, Prevalence_Display) %>%
  pivot_wider(names_from = Stratum_Label, values_from = Prevalence_Display) %>%
  left_join(
    unit_annotation %>%
      select(Taxon, Unit_Type, GTDB_Family, GTDB_Genus, mOTU_IDs, Number_of_mOTUs),
    by = c("Taxon")
  ) %>%
  relocate(Unit_Type, GTDB_Family, GTDB_Genus, mOTU_IDs, Number_of_mOTUs, .after = Taxon) %>%
  mutate(Taxon = as.character(Taxon))

write_csv(
  species_prevalence_wide,
  "results/tables/Supplementary_Table06_Species_Prevalence.csv"
)


# ==============================================================================
# 9. Summary to console
# ==============================================================================

cat("\n============================================================\n")
cat("Order-level prevalence (as in Figure 3a / Supplementary Table 5):\n")
print(
  order_stats %>%
    filter(Stratum_Type %in% c("Overall", "Analysis_Group", "Region")) %>%
    transmute(Stratum_Type, Stratum, Total_Samples, Positive_Samples,
              Prevalence = round(Prevalence_Percentage, 2)),
  n = Inf
)

cat("\nTop 10 units by prevalence in Analysis_Group Sub-Saharan Africa:\n")
print(
  unit_stats_long %>%
    filter(Stratum_Type == "Analysis_Group", Stratum == "Sub-Saharan Africa", Taxon != ORDER_LABEL) %>%
    arrange(desc(Prevalence_Percentage)) %>%
    transmute(Taxon, SSA_Prevalence = round(Prevalence_Percentage, 1)) %>%
    head(10)
)

cat("\nOutputs:\n")
cat("  results/tables/Supplementary_Table_Gastranaerophilales_Species_Prevalence_Long.csv\n")
cat("  results/tables/Supplementary_Table06_Species_Prevalence.csv\n")
cat("============================================================\n")
