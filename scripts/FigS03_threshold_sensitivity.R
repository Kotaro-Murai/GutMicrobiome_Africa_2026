# ==============================================================================
# Script: FigS03_threshold_sensitivity.R
# Author: Kotaro Murai
# Description: Prevalence of Gastranaerophilales at four detection thresholds
#              (> 0, > 0.001%, > 0.01% [main], > 0.1%) by population group, region and
#              lifestyle (Supplementary Figure 3).
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
# Output: results/figures/Supplementary_Figure03_Threshold_Sensitivity
#         results/tables/Supplementary_Table_Threshold_Sensitivity.tsv
# ==============================================================================

library(tidyverse)
library(data.table)
library(patchwork)

# Load custom plotting themes
source("scripts/00_plot_styles.R")

# Create output directories if they do not exist
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 0. Configuration & Parameters
# ==============================================================================
THRESHOLDS       <- c(0, 1e-5, 1e-4, 1e-3)   # Relative abundance thresholds tested
MAIN_THRESHOLD   <- 1e-4                     # Threshold used in the main analyses
THRESHOLD_LABELS <- c(">0", ">0.001%", ">0.01%", ">0.1%")
MIN_SAMPLES      <- 10                       # Same minimum group size as 09
TARGET_TAXON     <- "o__Gastranaerophilales"

# --- Taxonomy ---
taxa_data <- fread("data/mOTUs_3.0.0_GTDB_tax.tsv.gz") %>% as.data.frame()
colnames(taxa_data)[1] <- "id"

# Sum of target mOTUs divided by the sum of all columns (including unassigned "-1")
target_fraction <- function(motus) {
  ids <- str_extract(colnames(motus), "(?<=\\[)[^\\[\\]]+(?=\\]$)")
  target_cols <- colnames(motus)[ids %in% taxa_data$id[taxa_data$order == TARGET_TAXON]]
  frac <- rowSums(motus[, target_cols, drop = FALSE]) / rowSums(motus)
  replace_na(frac, 0)
}

# ==============================================================================
# 1. Human Metagenomes (as in 09 and FigS04_1_lifestyle_prevalence)
# ==============================================================================
cat("Loading human metagenome data...\n")

species_data <- fread("data/metalog_motus3_processed.tsv.gz", showProgress = FALSE) %>%
  column_to_rownames(var = "rowname")

df_human <- fread("data/metadata_with_groups_processed.tsv.gz") %>%
  as.data.frame() %>%
  inner_join(data.frame(sample_alias = rownames(species_data),
                        Relative_Abundance = target_fraction(species_data)),
             by = "sample_alias")

rm(species_data); gc()

# ==============================================================================
# 2. Prevalence Across Thresholds
# ==============================================================================
cat("Calculating prevalence across thresholds...\n")

prevalence_by_threshold <- function(df, group_col, grouping_name) {
  df <- df %>%
    rename(Group = all_of(group_col)) %>%
    filter(!is.na(Group), Group != "") %>%
    group_by(Group) %>%
    filter(n() >= MIN_SAMPLES) %>%
    ungroup()
  map_dfr(THRESHOLDS, function(th) {
    df %>%
      group_by(Group) %>%
      summarise(
        TotalSamples = n(),
        PositiveSamples = sum(Relative_Abundance > th),
        Prevalence = (PositiveSamples / TotalSamples) * 100,
        .groups = "drop"
      ) %>%
      mutate(Threshold = th, .before = 1)
  }) %>%
    mutate(Grouping = grouping_name, .before = 1)
}

prev_stats <- bind_rows(
  prevalence_by_threshold(df_human, "Analysis_Group", "Human: analysis group"),
  prevalence_by_threshold(df_human, "region", "Human: geographic region"),
  prevalence_by_threshold(df_human, "lifestyle", "Human: lifestyle")
) %>%
  mutate(Threshold_Label = factor(THRESHOLD_LABELS[match(Threshold, THRESHOLDS)],
                                  levels = THRESHOLD_LABELS))

# Rank agreement with the main threshold (Spearman) and top-ranked group per threshold
# (console only)
rank_summary <- prev_stats %>%
  group_by(Grouping) %>%
  group_modify(function(d, key) {
    main <- d %>% filter(Threshold == MAIN_THRESHOLD)
    d %>%
      group_by(Threshold, Threshold_Label) %>%
      summarise(
        Spearman_vs_Main = cor(Prevalence, main$Prevalence[match(Group, main$Group)],
                               method = "spearman"),
        Top_Group = Group[which.max(Prevalence)],
        Top_Prevalence = max(Prevalence),
        .groups = "drop"
      )
  }) %>%
  ungroup()

print(rank_summary, n = Inf)

# ==============================================================================
# 3. Heatmaps (rows: groups; columns: thresholds)
# ==============================================================================
cat("Generating heatmaps...\n")

# Fixed row orders; regions are ordered by prevalence at the main threshold
fixed_orders <- list(
  "Human: analysis group" = c("Sub-Saharan Africa", "Other Non-Industrialized", "Industrialized"),
  "Human: lifestyle" = c("Hunter-gatherer", "Rural_agrarian / traditional",
                         "Peri-urban / semi-urban", "Urban")
)

plot_heatmap <- function(grouping_name, title) {
  d <- prev_stats %>% filter(Grouping == grouping_name)
  row_order <- fixed_orders[[grouping_name]]
  if(is.null(row_order)) {
    row_order <- d %>%
      filter(Threshold == MAIN_THRESHOLD) %>%
      arrange(desc(Prevalence), desc(TotalSamples)) %>%
      pull(Group)
  }
  n_lookup <- d %>% distinct(Group, TotalSamples)
  group_display <- if_else(n_lookup$Group %in% names(lifestyle_display),
                           lifestyle_display[n_lookup$Group], n_lookup$Group)
  row_labels <- setNames(paste0(group_display, " (", format(n_lookup$TotalSamples, big.mark = ",", trim = TRUE), ")"),
                         n_lookup$Group)

  ggplot(d, aes(x = Threshold_Label, y = factor(Group, levels = rev(row_order)), fill = Prevalence)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.1f", Prevalence)), size = 6 / .pt) +
    scale_fill_gradient2(
      low = "#74ADD1",
      mid = "#FFFFCF",
      high = "#F46D43",
      midpoint = 50,
      limits = c(0, 100),
      name = "Prevalence (%)"
    ) +
    scale_y_discrete(labels = row_labels) +
    scale_x_discrete(position = "top",
                     labels = function(x) if_else(x == THRESHOLD_LABELS[THRESHOLDS == MAIN_THRESHOLD],
                                                  paste0(x, "\n(main)"), x)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_nature(base_size = 6) +
    theme(
      axis.text.y = element_text(size = 6, color = "black"),
      axis.text.x = element_text(size = 6, color = "black"),
      axis.ticks = element_blank(),
      panel.grid.major = element_blank(),
      panel.border = element_blank(),
      plot.title = element_text(size = 7, face = "plain")
    )
}

p_group     <- plot_heatmap("Human: analysis group", "Analysis group")
p_region    <- plot_heatmap("Human: geographic region", "Geographic region")
p_lifestyle <- plot_heatmap("Human: lifestyle", "Lifestyle")

n_rows <- prev_stats %>% distinct(Grouping, Group) %>% count(Grouping) %>% deframe()

p_combined <- (p_group / p_region / p_lifestyle) +
  plot_layout(heights = n_rows[c("Human: analysis group", "Human: geographic region",
                                 "Human: lifestyle")],
              guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom",
        legend.key.width = unit(5, "mm"), legend.key.height = unit(1.5, "mm")) &
  supp_tag_theme

# ==============================================================================
# 4. Export Plots and Tables
# ==============================================================================
cat("Exporting plot and table...\n")

outfile <- "results/figures/Supplementary_Figure03_Threshold_Sensitivity"
save_supp_figure(p_combined, outfile, width = 90, height = 100)

write_tsv(prev_stats %>% select(Grouping, Group, Threshold = Threshold_Label,
                                TotalSamples, PositiveSamples, Prevalence),
          "results/tables/Supplementary_Table_Threshold_Sensitivity.tsv")

cat("Analysis complete! Outputs saved to results/ directory.\n")
