# ==============================================================================
# Script: FigS04_2_lifestyle_within_study.R
# Author: Kotaro Murai
# Description: Within-study comparisons of Gastranaerophilales abundance between
#              sampling locations in Sub-Saharan Africa, for studies with >= 2 lifestyle
#              categories (Supplementary Figure 4b), combined with panel a.
#              Two-sided Wilcoxon rank-sum tests on log10 abundance between all pairs of
#              locations within each study; Bonferroni correction within each study. Pairs
#              with adjusted P < 0.05 are marked.
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
#        results/figures/_panels/Supplementary_Figure04a_Lifestyle_Prevalence.rds
# Output: results/figures/Supplementary_Figure04_Lifestyle
#         results/tables/Supplementary_Table_Lifestyle_WithinStudy.csv
# Run after: FigS04_1_lifestyle_prevalence.R
# ==============================================================================

library(tidyverse)
library(data.table)
library(ggpubr)
library(patchwork)
library(countrycode)

# Load custom plot styles
source("scripts/00_plot_styles.R")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# AWI-Gen 2 (shown first)
awigen_study <- "Maghini_2025_women_Africa"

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
  rownames_to_column("sample_alias") %>%
  mutate(log10_Abundance = log10(Raw_Abundance + 1e-4))

# --- 3. Merge and Process Metadata ---
cat("Merging with metadata...\n")
lifestyle_levels <- c(
  "Hunter-gatherer",
  "Rural_agrarian / traditional",
  "Peri-urban / semi-urban",
  "Urban"
)
lifestyle_short <- c(
  "Hunter-gatherer"              = "Hunter-gatherer",
  "Rural_agrarian / traditional" = "Rural",
  "Peri-urban / semi-urban"      = "Peri-urban",
  "Urban"                        = "Urban"
)

df_analysis <- d_target %>%
  left_join(md, by = "sample_alias") %>%
  filter(!is.na(lifestyle)) %>%
  mutate(
    country_iso3 = countrycode(country, origin = "country.name", destination = "iso3c"),
    study_short = str_extract(study, "^.*?_\\d{4}"),
    lifestyle = factor(lifestyle, levels = lifestyle_levels)
  )

# Studies containing >= 2 lifestyle categories (within-study contrasts possible)
multi_studies <- df_analysis %>%
  group_by(study) %>%
  filter(n_distinct(lifestyle) >= 2) %>%
  ungroup()

cat("Studies with >= 2 lifestyle categories:\n")
print(multi_studies %>% count(study_short, country, location, lifestyle))

# ==============================================================================
# 4. Statistics: pairwise location comparisons within each study
# ==============================================================================
cat("Calculating within-study statistics...\n")

df_plot <- multi_studies %>%
  mutate(
    lifestyle_lab = factor(lifestyle_short[as.character(lifestyle)], levels = lifestyle_short),
    countries = map_chr(study, ~ paste(sort(unique(country_iso3[study == .x])), collapse = ", ")),
    facet_label = paste0(study_short, "\n(", countries, ")"),
    site_label = paste0(location, "\n(", lifestyle_lab, ")"),
    site_label = fct_reorder(site_label, as.numeric(lifestyle) * 100 - log10_Abundance, .fun = mean)
  )
facet_levels <- df_plot %>%
  distinct(study, study_short, facet_label) %>%
  arrange(study != awigen_study, study_short) %>%
  pull(facet_label)
df_plot <- df_plot %>% mutate(facet_label = factor(facet_label, levels = facet_levels))

stats_table <- df_plot %>%
  group_by(study_short, facet_label) %>%
  group_modify(function(x, key) {
    sites <- x %>% distinct(location, site_label, lifestyle) %>% arrange(site_label)
    combn(seq_len(nrow(sites)), 2, simplify = FALSE) %>%
      map_dfr(function(ij) {
        g1 <- x %>% filter(location == sites$location[ij[1]])
        g2 <- x %>% filter(location == sites$location[ij[2]])
        tibble(
          Location1 = sites$location[ij[1]], Location2 = sites$location[ij[2]],
          Lifestyle1 = as.character(sites$lifestyle[ij[1]]),
          Lifestyle2 = as.character(sites$lifestyle[ij[2]]),
          group1 = as.character(sites$site_label[ij[1]]),
          group2 = as.character(sites$site_label[ij[2]]),
          N1 = nrow(g1), N2 = nrow(g2),
          Median_log10_1 = median(g1$log10_Abundance),
          Median_log10_2 = median(g2$log10_Abundance),
          P_value = wilcox.test(g1$log10_Abundance, g2$log10_Abundance, exact = FALSE)$p.value
        )
      })
  }) %>%
  mutate(P_adj = p.adjust(P_value, method = "bonferroni")) %>%   # within study
  ungroup()

print(stats_table %>% select(study_short, Location1, Location2, N1, N2, P_value, P_adj),
      n = Inf, width = Inf)

signif_label <- function(p) {
  case_when(
    p <= 0.0001 ~ "****",
    p <= 0.001  ~ "***",
    p <= 0.01   ~ "**",
    p <= 0.05   ~ "*",
    TRUE        ~ ""
  )
}

# ==============================================================================
# 5. Figure
# ==============================================================================
cat("Generating figure...\n")

y_min <- min(df_plot$log10_Abundance) - 0.2
y_max_data <- max(df_plot$log10_Abundance)
y_step <- 0.22

# Significance lines: x positions are counted within each facet; shorter spans
# first, each on the lowest level where it does not overlap another line.
site_pos <- df_plot %>%
  distinct(facet_label, site_label) %>%
  arrange(facet_label, site_label) %>%
  group_by(facet_label) %>%
  mutate(pos = row_number()) %>%
  ungroup() %>%
  mutate(site_label = as.character(site_label))

pack_levels <- function(x1, x2) {
  level <- integer(length(x1))
  for (i in seq_along(x1)) {
    lv <- 1
    prev <- seq_len(i - 1)
    while (any(level[prev] == lv & x1[prev] < x2[i] & x2[prev] > x1[i])) lv <- lv + 1
    level[i] <- lv
  }
  level
}

sig_pairs <- stats_table %>%
  filter(P_adj < 0.05) %>%
  mutate(p.adj.signif = signif_label(P_adj)) %>%
  left_join(site_pos %>% rename(group1 = site_label, x_a = pos), by = c("facet_label", "group1")) %>%
  left_join(site_pos %>% rename(group2 = site_label, x_b = pos), by = c("facet_label", "group2")) %>%
  mutate(x1 = pmin(x_a, x_b), x2 = pmax(x_a, x_b)) %>%
  group_by(facet_label) %>%
  arrange(x2 - x1, x1, .by_group = TRUE) %>%
  mutate(y.position = y_max_data + 0.15 + (pack_levels(x1, x2) - 1) * y_step) %>%
  ungroup()

y_top <- if (nrow(sig_pairs) > 0) max(sig_pairs$y.position) + 0.2 else y_max_data + 0.2

p_fig <- ggplot(df_plot, aes(x = site_label, y = log10_Abundance)) +
  geom_boxplot(aes(fill = lifestyle), outlier.shape = NA, alpha = 0.8, color = "gray20", linewidth = 0.25) +
  geom_jitter(width = 0.2, size = 0.3, alpha = 0.5, color = "gray40", stroke = 0) +
  facet_grid(~ facet_label, scales = "free_x", space = "free_x") +
  scale_y_continuous(limits = c(y_min, y_top), expand = expansion(mult = c(0.02, 0))) +
  scale_fill_manual(values = lifestyle_colors) +
  labs(y = expression(Log[10] ~ "relative abundance"), x = NULL) +
  theme_nature() +
  supp_strip_theme +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, lineheight = 0.85),
    panel.spacing = unit(1, "mm")
  )
if (nrow(sig_pairs) > 0) {
  p_fig <- p_fig +
    geom_segment(data = sig_pairs,
                 aes(x = x1 + 0.15, xend = x2 - 0.15, y = y.position, yend = y.position),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_text(data = sig_pairs,
              aes(x = (x1 + x2) / 2, y = y.position, label = p.adj.signif),
              inherit.aes = FALSE, size = 6 / .pt, vjust = 0.2)
}

panel_a_file <- "results/figures/_panels/Supplementary_Figure04a_Lifestyle_Prevalence.rds"
if (!file.exists(panel_a_file))
  stop("Run scripts/FigS04_1_lifestyle_prevalence.R first (", panel_a_file, " not found).")
p_a <- readRDS(panel_a_file)

# a: prevalence by lifestyle and location; b: within-study comparisons
p_combined <- (wrap_elements(full = p_a) + labs(tag = "a") + supp_tag_theme) /
  (wrap_elements(full = p_fig) + labs(tag = "b") + supp_tag_theme) +
  plot_layout(heights = c(1.15, 1))   # a has long x labels: give it a little more

outfile_plot <- "results/figures/Supplementary_Figure04_Lifestyle"
save_supp_figure(p_combined, outfile_plot, width = 180, height = 150)

write_csv(stats_table %>%
            transmute(Study = study_short, Location1, Lifestyle1, Location2, Lifestyle2,
                      N1, N2, Median_log10_1, Median_log10_2, P_value, P_adj_Bonferroni = P_adj),
          "results/tables/Supplementary_Table_Lifestyle_WithinStudy.csv")

cat("Successfully saved within-study lifestyle figure and table\n")
