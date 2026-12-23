# ==============================================================================
# Script: TableS01_sample_metadata.R
# Author: Kotaro Murai
# Description: Sample metadata and country-level summaries of the metagenomic
#              (Supplementary Tables 1 and 2) and 16S rRNA cohorts
#              (Supplementary Tables 9 and 10).
# Input: data/metadata_with_groups_processed.tsv.gz
#        data/16s_metadata_processed.tsv.gz
# Output: results/tables/Supplementary_Table01_Metagenomic_Samples.csv
#         results/tables/Supplementary_Table02_Countries.csv
#         results/tables/Supplementary_Table09_16S_Samples.csv
#         results/tables/Supplementary_Table10_16S_Countries.csv
# ==============================================================================

library(tidyverse)
library(countrycode)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Mean without missing values; NA if all values are missing
mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

# ==============================================================================
# 1. Metagenomic Samples (Supplementary Tables 1 and 2)
# ==============================================================================
metadata <- read_tsv("data/metadata_with_groups_processed.tsv.gz",
                     show_col_types = FALSE, guess_max = 1e6)

metadata %>%
  select(sample_alias, sex, age, bmi, country, disease, study, region) %>%
  write_csv("results/tables/Supplementary_Table01_Metagenomic_Samples.csv")

metadata %>%
  group_by(country, region) %>%
  summarise(
    N_samples = n(),
    N_studies = n_distinct(study),
    Age_available = sum(!is.na(age)),
    Age_mean = mean_or_na(age),
    Sex_available = sum(!is.na(sex)),
    Male_percent = 100 * mean_or_na(sex == "male"),
    BMI_available = sum(!is.na(bmi)),
    BMI_mean = mean_or_na(bmi),
    Disease_available = sum(!is.na(disease)),
    Control_n = sum(disease == "Control", na.rm = TRUE),
    Disease_n = sum(disease != "Control", na.rm = TRUE),
    Analysis_Group = first(Analysis_Group),
    World_Bank_Income = first(category),
    .groups = "drop"
  ) %>%
  arrange(desc(N_samples)) %>%
  write_csv("results/tables/Supplementary_Table02_Countries.csv")

# ==============================================================================
# 2. 16S rRNA Samples (Supplementary Tables 9 and 10)
# ==============================================================================
metadata_16s <- read_tsv("data/16s_metadata_processed.tsv.gz",
                         show_col_types = FALSE, guess_max = 1e6)

metadata_16s %>%
  select(srs, srr, project, instrument, geo_loc_name, region) %>%
  write_csv("results/tables/Supplementary_Table09_16S_Samples.csv")

metadata_16s %>%
  mutate(country = countrycode(iso, "iso2c", "country.name"),
         region = countrycode(iso, "iso2c", "region")) %>%
  group_by(country, region) %>%
  summarise(N_samples = n(), N_project = n_distinct(project), .groups = "drop") %>%
  arrange(desc(N_samples)) %>%
  write_csv("results/tables/Supplementary_Table10_16S_Countries.csv")

cat("Saved Supplementary Tables 1, 2, 9 and 10.\n")
