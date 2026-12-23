# ==============================================================================
# Script: TableS08_lifestyle_classification.R
# Author: Kotaro Murai
# Description: Lifestyle category of each sub-Saharan African study population
#              (study x location) with sample size, Gastranaerophilales prevalence, and the
#              basis and reference of the assignment (Supplementary Table 8).
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
#        data/lifestyle_classification_basis.csv (curated basis and references)
# Output: results/tables/Supplementary_Table08_Lifestyle_Classification.csv
# ==============================================================================

library(tidyverse)
library(data.table)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

file_out <- "results/tables/Supplementary_Table08_Lifestyle_Classification.csv"
file_basis <- "data/lifestyle_classification_basis.csv"
TARGET_TAXON <- "o__Gastranaerophilales"
DETECTION_THRESHOLD <- 1e-4   # relative abundance > 0.01%, as in 09

lifestyle_levels <- c("Hunter-gatherer", "Rural_agrarian / traditional",
                      "Peri-urban / semi-urban", "Urban")

# ==============================================================================
# 1. Load data
# ==============================================================================
cat("Loading data...\n")
md <- read_tsv("data/metadata_with_groups_processed.tsv.gz", show_col_types = FALSE,
               guess_max = 50000)

d_raw <- fread("data/metalog_motus3_processed.tsv.gz") %>% data.frame(check.names = FALSE)
rownames(d_raw) <- d_raw[, 1]
d_raw <- d_raw[, -1]

md_tax <- fread("data/mOTUs_3.0.0_GTDB_tax.tsv.gz") %>% data.frame(check.names = FALSE)

# Order-level abundance (as in 11)
colnames(d_raw) <- if_else(
  str_detect(colnames(d_raw), "\\["),
  str_extract(colnames(d_raw), "(?<=\\[)[^\\[\\]]+(?=\\]$)"),
  colnames(d_raw)
)
if ("-1" %in% colnames(d_raw)) d_raw <- d_raw[, -which(colnames(d_raw) == "-1")]
md2 <- md_tax %>% filter(id %in% colnames(d_raw)) %>% arrange(match(id, colnames(d_raw)))
stopifnot(identical(md2$id, colnames(d_raw)))
d_agg <- t(rowsum(t(d_raw), group = md2$order)) %>% data.frame(check.names = FALSE)

gastra <- tibble(sample_alias = rownames(d_agg),
                 Abundance = d_agg[[TARGET_TAXON]])

# ==============================================================================
# 2. Build table
# ==============================================================================
cat("Building table...\n")
samples <- md %>%
  filter(!is.na(lifestyle)) %>%
  left_join(gastra, by = "sample_alias")
stopifnot(!any(is.na(samples$Abundance)))
stopifnot(all(samples$lifestyle %in% lifestyle_levels))

classification <- samples %>%
  group_by(Study = study, Country = country, Location = location,
           Lifestyle_Category = lifestyle) %>%
  summarise(N_samples = n(),
            Gastranaerophilales_Prevalence_Percent = round(100 * mean(Abundance > DETECTION_THRESHOLD), 1),
            .groups = "drop")

# Each study x location must have a single category
stopifnot(!anyDuplicated(classification[c("Study", "Location")]))

classification <- classification %>%
  mutate(Lifestyle_Category = factor(Lifestyle_Category, levels = lifestyle_levels)) %>%
  left_join(read_csv(file_basis, show_col_types = FALSE), by = c("Study", "Location")) %>%
  arrange(Study, Lifestyle_Category, Country, Location) %>%
  select(Study, Country, Location, Lifestyle_Category, N_samples,
         Gastranaerophilales_Prevalence_Percent, Basis, Reference)
stopifnot(!anyNA(classification$Basis), !anyNA(classification$Reference))

# ==============================================================================
# 3. Write
# ==============================================================================
write_csv(classification, file_out, na = "")

cat(sprintf("Populations: %d; studies: %d; samples: %d\n",
            nrow(classification), n_distinct(classification$Study),
            sum(classification$N_samples)))
print(count(classification, Lifestyle_Category, name = "N_populations"))
cat("Written:", file_out, "\n")
