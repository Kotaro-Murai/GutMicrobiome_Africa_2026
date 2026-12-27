# ==============================================================================
# Script: FigS11_isolation_source.R
# Author: Kotaro Murai
# Description: KO repertoires of human-derived vs non-human-derived (animal,
#              environment) Gastranaerophilales genomes (GTDB species representatives)
#              (Supplementary Figure 11).
#              KOs are compared between Human and Non-human (Fisher's exact test, BH;
#              FDR < 0.05 and |prevalence difference| > 0.3).
# Input: data/vampirovibrionia_representatives.tsv (isolation source in Source),
#        data/genome_ko_presence_absence.tsv, data/kegg/
# Output: results/figures/Supplementary_Figure11_Source_Comparison
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)
library(data.table)
library(vegan)
source("scripts/00_kegg_reference.R")  # local KEGG tables (00_fetch_kegg_reference.R)
library(patchwork)

source("scripts/00_plot_styles.R")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# Input Files & Parameters
file_meta <- "data/vampirovibrionia_representatives.tsv"
file_ko_matrix <- "data/genome_ko_presence_absence.tsv"

TARGET_ORDER <- "Gastranaerophilales"
SIG_FDR <- 0.05
SIG_DIFF <- 0.30
MIN_PREV_TEST <- 0.10      # test KOs present in > 10% of genomes in either group (cf. 14)

# ==============================================================================
# 1. Load Data
# ==============================================================================
cat("=== Step 1: Loading Data ===\n")

# Isolation source: Human / Animal / Environment / Unknown
source_known <- read_tsv(file_meta, show_col_types = FALSE) %>%
  filter(Order == TARGET_ORDER, Source != "Unknown") %>%
  select(Genome_accession, Source)

ko_matrix <- fread(file_ko_matrix) %>% as.data.frame()
genome_col <- colnames(ko_matrix)[1]

ko_mat <- ko_matrix %>%
  filter(.data[[genome_col]] %in% source_known$Genome_accession) %>%
  column_to_rownames(genome_col) %>%
  as.matrix()
ko_mat <- +(ko_mat > 0)
ko_mat <- ko_mat[, colSums(ko_mat) > 0, drop = FALSE]
source_known <- source_known %>% slice(match(rownames(ko_mat), Genome_accession))
stopifnot(identical(source_known$Genome_accession, rownames(ko_mat)))

# ==============================================================================
# 2. KO Comparison by Source
# ==============================================================================
cat("=== Step 2: KO Statistics ===\n")

ko_list <- kegg_list_ko()
ko_names <- tibble(KO_ID = sub("ko:", "", names(ko_list)), KO_Name = unname(ko_list))

# Fisher's exact test of KO presence between two genome sets; KOs present in
# <= MIN_PREV_TEST of both sets are not tested
compare_groups <- function(mat, in_idx, out_idx) {
  a <- colSums(mat[in_idx, , drop = FALSE]);  n1 <- sum(in_idx)
  c <- colSums(mat[out_idx, , drop = FALSE]); n2 <- sum(out_idx)
  tested <- a / n1 > MIN_PREV_TEST | c / n2 > MIN_PREV_TEST
  p <- rep(NA_real_, length(a))
  p[tested] <- vapply(which(tested), function(i) {
    fisher.test(matrix(c(a[i], n1 - a[i], c[i], n2 - c[i]), nrow = 2, byrow = TRUE))$p.value
  }, numeric(1))
  tibble(
    KO_ID = colnames(mat),
    Difference = a / n1 - c / n2,
    FDR = p.adjust(p, method = "BH"),
    Category = case_when(
      FDR < SIG_FDR & Difference > SIG_DIFF ~ "Human-enriched",
      FDR < SIG_FDR & Difference < -SIG_DIFF ~ "Human-depleted",
      TRUE ~ "Not significant")
  )
}

main_stats <- compare_groups(ko_mat, source_known$Source == "Human", source_known$Source != "Human") %>%
  left_join(ko_names, by = "KO_ID")
print(count(main_stats, Category))

# ==============================================================================
# 3. Figure
# ==============================================================================
cat("=== Step 3: Figure ===\n")

source_colors <- c("Human" = "#D55E00", "Animal" = "#009E73", "Environment" = "#0072B2")

# (a) Number of genomes by source
p_a <- source_known %>%
  mutate(Source = factor(Source, levels = names(source_colors))) %>%
  count(Source) %>%
  ggplot(aes(Source, n, fill = Source)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), vjust = -0.4, size = 6 / .pt) +
  scale_fill_manual(values = source_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of genomes") +
  theme_nature()

# (b) PCoA of KO presence/absence (Jaccard)
pcoa <- cmdscale(vegdist(ko_mat, method = "jaccard", binary = TRUE), k = 2, eig = TRUE)
var_exp <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
p_b <- tibble(PCoA1 = pcoa$points[, 1], PCoA2 = pcoa$points[, 2],
              Source = factor(source_known$Source, levels = names(source_colors))) %>%
  arrange(desc(Source)) %>%
  ggplot(aes(PCoA1, PCoA2, color = Source)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(values = source_colors) +
  labs(x = sprintf("PCoA1 (%.1f%%)", var_exp[1]), y = sprintf("PCoA2 (%.1f%%)", var_exp[2]), color = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

# (c) Volcano plot, Human vs Non-human
p_c <- main_stats %>%
  filter(!is.na(FDR)) %>%
  ggplot(aes(Difference, -log10(FDR), color = Category)) +
  geom_hline(yintercept = -log10(SIG_FDR), linetype = "dashed", color = "gray60", linewidth = 0.2) +
  geom_vline(xintercept = c(-SIG_DIFF, SIG_DIFF), linetype = "dashed", color = "gray60", linewidth = 0.2) +
  geom_point(size = 0.5, alpha = 0.7) +
  ggrepel::geom_text_repel(data = ~ filter(.x, Category != "Not significant"),
                           aes(label = str_extract(KO_Name, "^[^;]+")), size = 6 / .pt,
                           max.overlaps = Inf, segment.size = 0.15, show.legend = FALSE) +
  scale_color_manual(values = c("Human-enriched" = "#D55E00", "Human-depleted" = "#0072B2",
                                "Not significant" = "#9CA3AF")) +
  labs(x = "Prevalence difference (Human \u2212 Non-human)", y = expression(-log[10]~FDR), color = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

# (d) Prevalence of the significant KOs by source
sig_kos <- main_stats %>% filter(Category != "Not significant") %>% arrange(Difference)
p_d <- as_tibble(ko_mat[, sig_kos$KO_ID, drop = FALSE]) %>%
  mutate(Source = source_known$Source) %>%
  pivot_longer(-Source, names_to = "KO_ID", values_to = "Present") %>%
  group_by(Source, KO_ID) %>%
  summarise(Prevalence = mean(Present), .groups = "drop") %>%
  left_join(sig_kos %>% select(KO_ID, KO_Name), by = "KO_ID") %>%
  mutate(Label = paste0(str_extract(KO_Name, "^[^;]+"), " (", KO_ID, ")"),
         Label = factor(Label, levels = unique(Label[match(sig_kos$KO_ID, KO_ID)])),
         Source = factor(Source, levels = rev(names(source_colors)))) %>%
  ggplot(aes(Prevalence * 100, Label, fill = Source)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = source_colors, breaks = names(source_colors)) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Genomes with KO (%)", y = NULL, fill = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

p_combined <- (p_a + p_b + plot_layout(widths = c(1, 2))) / (p_c + p_d) +
  plot_layout(heights = c(1, 1.3)) +
  plot_annotation(tag_levels = "a") &
  supp_tag_theme

outfile <- "results/figures/Supplementary_Figure11_Source_Comparison"
save_supp_figure(p_combined, outfile, width = 180, height = 150)

cat("Done.\n")
