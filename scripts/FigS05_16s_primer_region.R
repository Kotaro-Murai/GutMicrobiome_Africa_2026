# ==============================================================================
# Script: FigS05_16s_primer_region.R
# Author: Kotaro Murai
# Description: Regional prevalence of Gastranaerophilales in 16S rRNA data,
#              stratified by amplicon region (Supplementary Figure 5). Same thresholds as
#              10_Fig3a_prevalence_map_16s.R.
# Input: data/16s_metadata_processed.tsv.gz, data/16s_taxonomic_table_processed.csv.gz,
#        data/projects.csv.gz
# Output: results/figures/Supplementary_Figure05_16S_Region_by_Primer
#         results/tables/Supplementary_Table_16S_Region_by_Primer.tsv
# ==============================================================================

library(tidyverse)
library(data.table)
library(countrycode)

# Load custom plotting themes
source("scripts/00_plot_styles.R")

# Create output directories if they do not exist
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 0. Configuration & Parameters
# ==============================================================================
# Same thresholds as 10_Fig3a_prevalence_map_16s.R
ABUNDANCE_THRESHOLD <- 0.0001  # 0.01% relative abundance for detection
MIN_SAMPLES_BAR     <- 10      # Minimum samples per region x primer stratum for bar chart

# ==============================================================================
# 1. Load Data and Extract Target Taxon Abundance
# ==============================================================================
cat("Loading pre-processed data...\n")

md_clean <- fread("data/16s_metadata_processed.tsv.gz") %>% as.data.frame()
tax_file <- "data/16s_taxonomic_table_processed.csv.gz"

# Project-level amplicon region; missing annotations are kept as "Unknown"
amplicon_map <- fread("data/projects.csv.gz") %>%
  as.data.frame() %>%
  transmute(project, Amplicon_Region = if_else(is.na(amplicon) | amplicon == "", "Unknown", amplicon))

header <- names(fread(tax_file, nrows = 0))
target_taxon <- "Gastranaerophilales"
target_cols <- grep(target_taxon, header, value = TRUE)

if(length(target_cols) == 0) stop("Target taxon not found in header!")

# Function to process taxonomic table in chunks to preserve memory
process_chunk <- function(chunk, pos) {
  if(length(target_cols) > 1) {
    target_val <- rowSums(chunk[, target_cols, drop = FALSE], na.rm = TRUE)
  } else {
    target_val <- chunk[[target_cols]]
  }
  data.frame(
    id = chunk[[2]],
    Relative_Abundance = target_val,
    stringsAsFactors = FALSE
  )
}

df_abundance <- suppressMessages(read_csv_chunked(
  tax_file, callback = DataFrameCallback$new(process_chunk),
  chunk_size = 10000, show_col_types = FALSE
))

df_analysis <- md_clean %>%
  select(-any_of("Amplicon_Region")) %>%
  left_join(amplicon_map, by = "project") %>%
  inner_join(df_abundance, by = "id") %>%
  mutate(
    Detected = Relative_Abundance > ABUNDANCE_THRESHOLD,
    region_metalog = countrycode(iso, origin = "iso2c", destination = "region")
  ) %>%
  filter(!is.na(region_metalog), region_metalog != "")

# ==============================================================================
# 2. Regional Prevalence by Amplicon Region
# ==============================================================================
cat("Generating Bar Chart by amplicon region...\n")

# All strata are kept in the table; strata below MIN_SAMPLES_BAR are omitted from the plot only
primer_stats <- df_analysis %>%
  group_by(Amplicon_Region, region_metalog) %>%
  summarise(
    Studies = n_distinct(project),
    TotalSamples = n(),
    PositiveSamples = sum(Detected, na.rm = TRUE),
    Prevalence = (PositiveSamples / TotalSamples) * 100,
    .groups = "drop"
  )

# Regions ordered as in Figure 3a (overall prevalence); panels by sample size, Unknown last
region_order <- df_analysis %>%
  group_by(region_metalog) %>%
  summarise(Prevalence = mean(Detected), .groups = "drop") %>%
  arrange(desc(Prevalence)) %>%
  pull(region_metalog)

# Panel labels carry the number of studies and samples per amplicon region
primer_summary <- df_analysis %>%
  group_by(Amplicon_Region) %>%
  summarise(Studies = n_distinct(project), TotalSamples = n(), .groups = "drop") %>%
  arrange(Amplicon_Region == "Unknown", desc(TotalSamples)) %>%
  mutate(Label = sprintf("%s\n(%d %s, n = %s)", Amplicon_Region, Studies,
                         if_else(Studies == 1, "study", "studies"),
                         format(TotalSamples, big.mark = ",", trim = TRUE)))

primer_order  <- primer_summary$Amplicon_Region
primer_labels <- setNames(primer_summary$Label, primer_summary$Amplicon_Region)

# All amplicon x geographic regions are shown; empty strata remain blank
plot_data <- primer_stats %>%
  filter(TotalSamples >= MIN_SAMPLES_BAR) %>%
  mutate(
    region_metalog = factor(region_metalog, levels = region_order),
    Amplicon_Region = factor(Amplicon_Region, levels = primer_order)
  )

p_bar <- ggplot(plot_data, aes(x = region_metalog, y = Prevalence, fill = Prevalence)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.25) +
  geom_text(aes(label = paste0(PositiveSamples, "/", TotalSamples)),
            angle = 90, hjust = -0.1, size = 6 / .pt) +
  facet_wrap(~ Amplicon_Region, ncol = 5, drop = FALSE,
             labeller = as_labeller(primer_labels)) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_gradient2(
    low = "#74ADD1",
    mid = "#FFFFCF",
    high = "#F46D43",
    midpoint = 50,
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    name = "Prevalence (%)"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)), limits = c(0, 100),   # top room for count labels
                     breaks = seq(0, 100, 25), oob = scales::oob_keep) +
  coord_cartesian(clip = "off") +
  labs(
    x = NULL, y = "Prevalence (%)"
  ) +
  theme_nature(base_size = 6) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 6),
    axis.text.y = element_text(color = "black", size = 6),
    axis.title.y = element_text(size = 6),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(2, 2, 2, 10),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title.position = "left",
    legend.title = element_text(size = 6, vjust = 0.8),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
    legend.text = element_text(size = 6),
    legend.key.width = unit(5, "mm"), legend.key.height = unit(1.5, "mm"),
    legend.background = element_blank()
  ) +
  supp_strip_theme

# ==============================================================================
# 3. Export Plots and Tables
# ==============================================================================
cat("Exporting plot and table...\n")

outfile <- "results/figures/Supplementary_Figure05_16S_Region_by_Primer"
save_supp_figure(p_bar, outfile, width = 180, height = 90)

write_tsv(primer_stats %>% arrange(factor(Amplicon_Region, levels = primer_order), desc(Prevalence)),
          "results/tables/Supplementary_Table_16S_Region_by_Primer.tsv")

cat("Analysis complete! Outputs saved to results/ directory.\n")
