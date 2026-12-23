# ==============================================================================
# Script: FigS04_1_lifestyle_prevalence.R
# Description: Prevalence of Gastranaerophilales in Sub-Saharan Africa by lifestyle
#              (left; Fisher's exact tests) and by location within each lifestyle (right).
#              Saves panel a of Supplementary Figure 4; FigS04_2_lifestyle_within_study.R
#              combines it with panel b.
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
# Output: results/figures/_panels/Supplementary_Figure04a_Lifestyle_Prevalence.rds
# ==============================================================================

library(tidyverse)
library(data.table)
library(ggpubr)
library(patchwork)
library(countrycode)

# Load custom plot styles
source("scripts/00_plot_styles.R")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Load Data ---
cat("Loading data...\n")
md <- read_tsv("data/metadata_with_groups_processed.tsv.gz", show_col_types = FALSE)
d_raw_dt <- data.table::fread("data/metalog_motus3_processed.tsv.gz")
d_raw <- d_raw_dt %>% data.frame(check.names = FALSE)
rownames(d_raw) <- d_raw[, 1]
d_raw <- d_raw[, -1]

md_tax <- data.table::fread("data/mOTUs_3.0.0_GTDB_tax.tsv.gz") %>% data.frame(check.names = FALSE)

# --- 2. Extract Target Taxon ---
cat("Extracting and aggregating target taxon...\n")
colnames(d_raw) <- if_else(
  str_detect(colnames(d_raw), "\\["),
  str_extract(colnames(d_raw), "(?<=\\[)[^\\[\\]]+(?=\\]$)"),
  colnames(d_raw)
)
if("-1" %in% colnames(d_raw)) d_raw <- d_raw[, -which(colnames(d_raw) == "-1")]

md2 <- md_tax %>% filter(id %in% colnames(d_raw)) %>% arrange(match(id, colnames(d_raw)))
d_agg <- t(rowsum(t(d_raw), group = md2$order)) %>% data.frame(check.names = FALSE)

target_taxon <- "o__Gastranaerophilales"
d_target <- d_agg %>%
  select(Raw_Abundance = all_of(target_taxon)) %>%
  rownames_to_column("sample_alias")

# --- 3. Merge and Process Metadata ---
cat("Merging with metadata and creating formatted labels...\n")
df_analysis <- d_target %>%
  left_join(md, by = "sample_alias") %>%
  filter(!is.na(lifestyle)) %>%
  mutate(
    country_iso3 = countrycode(country, origin = "country.name", destination = "iso3c"),
    study_short = str_extract(study, "^.*?_\\d{4}"),
    plot_label = paste0(location, "_", country_iso3, " (", study_short, ")"),
    Presence = if_else(Raw_Abundance > 0.0001, 1, 0)
  ) %>%
  mutate(lifestyle = factor(lifestyle, levels = c(
    "Hunter-gatherer",
    "Rural_agrarian / traditional",
    "Peri-urban / semi-urban",
    "Urban"
  )))
label_order <- df_analysis %>%
  group_by(plot_label) %>%
  summarize(prevalence = mean(Presence) * 100) %>%
  arrange(desc(prevalence)) %>%
  pull(plot_label)

df_analysis <- df_analysis %>%
  mutate(plot_label = factor(plot_label, levels = label_order))

# ==============================================================================
# 4. Calculate Prevalence
# ==============================================================================
cat("Calculating prevalence...\n")
prev_lifestyle <- df_analysis %>%
  group_by(lifestyle) %>%
  summarise(
    n_total = n(),
    n_present = sum(Presence),
    prevalence = (n_present / n_total) * 100,
    .groups = "drop"
  )
prev_location <- df_analysis %>%
  group_by(lifestyle, plot_label) %>%
  summarise(
    n_total = n(),
    n_present = sum(Presence),
    prevalence = (n_present / n_total) * 100,
    .groups = "drop"
  )

# ==============================================================================
# 5. Plotting: Left (Lifestyle Overall) with Statistical Significance
# ==============================================================================
cat("Calculating pairwise statistics for prevalence (Fisher's exact test)...\n")

lifestyle_levels <- levels(df_analysis$lifestyle)
comparisons <- combn(lifestyle_levels, 2, simplify = FALSE)

stat_pvals <- map_dfr(comparisons, function(comp) {
  sub_df <- df_analysis %>% filter(lifestyle %in% comp)
  tbl <- table(sub_df$lifestyle, sub_df$Presence)
  tbl <- tbl[rowSums(tbl) > 0, ]
  res <- fisher.test(tbl)

  tibble(
    group1 = comp[1],
    group2 = comp[2],
    p = res$p.value
  )
}) %>%
  mutate(
    p.adj = p.adjust(p, method = "bonferroni"),
    p.adj.signif = case_when(
      p.adj <= 0.0001 ~ "****",
      p.adj <= 0.001  ~ "***",
      p.adj <= 0.01   ~ "**",
      p.adj <= 0.05   ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  filter(p.adj.signif != "ns")
if (nrow(stat_pvals) > 0) {
  # Significance lines: shorter comparisons first, each on the lowest level
  # where it does not overlap another line
  stat_pvals <- stat_pvals %>%
    mutate(x1 = match(group1, lifestyle_levels), x2 = match(group2, lifestyle_levels)) %>%
    arrange(x2 - x1, x1)
  level <- integer(nrow(stat_pvals))
  for (i in seq_len(nrow(stat_pvals))) {
    lv <- 1
    while (any(level[seq_len(i - 1)] == lv &
               stat_pvals$x1[seq_len(i - 1)] < stat_pvals$x2[i] &
               stat_pvals$x2[seq_len(i - 1)] > stat_pvals$x1[i])) lv <- lv + 1
    level[i] <- lv
  }
  stat_pvals <- stat_pvals %>% mutate(y.position = 103 + (level - 1) * 7)
  max_y_left <- max(stat_pvals$y.position) + 5
} else {
  max_y_left <- 100
}

cat("Generating Left Plot (Lifestyle Prevalence)...\n")

p_left <- ggplot(prev_lifestyle, aes(x = lifestyle, y = prevalence, fill = lifestyle)) +
  geom_col(alpha = 0.8, color = "gray20", linewidth = 0.25) +
  {if (nrow(stat_pvals) > 0) list(
    geom_segment(data = stat_pvals,
                 aes(x = x1 + 0.15, xend = x2 - 0.15, y = y.position, yend = y.position),
                 inherit.aes = FALSE, linewidth = 0.25),
    geom_text(data = stat_pvals,
              aes(x = (x1 + x2) / 2, y = y.position, label = p.adj.signif),
              inherit.aes = FALSE, size = 6 / .pt, vjust = 0.2)
  )} +
  scale_y_continuous(
    limits = c(0, max_y_left),
    breaks = seq(0, 100, by = 25),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(values = lifestyle_colors) +
  scale_x_discrete(labels = lifestyle_display) +
  labs(
    y = "Prevalence (%)",
    x = NULL
  ) +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

# ==============================================================================
# 6. Plotting: Right (Location Prevalence)
# ==============================================================================
cat("Generating Right Plot (Location Prevalence)...\n")

p_right <- ggplot(prev_location, aes(x = plot_label, y = prevalence, fill = lifestyle)) +
  geom_col(alpha = 0.8, color = "gray20", linewidth = 0.25) +
  facet_grid(~ lifestyle, scales = "free_x", space = "free_x",
             labeller = labeller(lifestyle = lifestyle_display)) +
  scale_y_continuous(
    limits = c(0, max_y_left),
    breaks = seq(0, 100, by = 25),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(values = lifestyle_colors) +
  labs(
    y = NULL,
    x = NULL
  ) +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "none",

    panel.border = element_rect(color = "gray60", fill = NA, linewidth = 0.25),
    panel.spacing = unit(1, "mm")
  ) +
  supp_strip_theme

# ==============================================================================
# 7. Combine and Save Panel a
# ==============================================================================
cat("Saving panel a of Supplementary Figure 4...\n")

p_combined <- p_left + p_right +
  plot_layout(widths = c(1, 5))

dir.create("results/figures/_panels", showWarnings = FALSE, recursive = TRUE)
saveRDS(p_combined, "results/figures/_panels/Supplementary_Figure04a_Lifestyle_Prevalence.rds")
