# ==============================================================================
# Script: FigS01_income_pca.R
# Author: Kotaro Murai
# Description: PCA of species-level profiles with country centroids (as in
#              Figure 1b), colored by World Bank income category (Supplementary Figure 1).
# Input: data/metalog_motus3_processed.tsv.gz, data/metadata_with_groups_processed.tsv.gz
# Output: results/figures/Supplementary_Figure01_Income_PCA
# ==============================================================================

library(tidyverse)
library(patchwork)
library(ggrepel)

source("scripts/00_plot_styles.R")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

income_levels <- c("High income", "Upper-middle income",
                   "Lower-middle income", "Low income")

income_colors <- c(
  "High income"         = "#1b9e77",
  "Upper-middle income" = "#d95f02",
  "Lower-middle income" = "#7570b3",
  "Low income"          = "#e7298a"
)


# ==============================================================================
# 1. Load data
# ==============================================================================

cat("Loading data...\n")
Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)

metadata <- read_tsv("data/metadata_with_groups_processed.tsv.gz",
                     show_col_types = FALSE, guess_max = 100000)

species_data <- read_tsv("data/metalog_motus3_processed.tsv.gz",
                         show_col_types = FALSE) %>%
  column_to_rownames(var = "rowname")

stopifnot(identical(rownames(species_data), metadata$sample_alias))



# ==============================================================================
# 2. PCA (same filtering and transformation as 02_Fig1b_country_pca.R)
# ==============================================================================

# Species with mean relative abundance > 0.01% and prevalence > 10%
keep <- colMeans(species_data) > 1E-4 & colMeans(species_data > 0) > 0.1
d.pr <- prcomp(log10(species_data[, keep] + 1E-4))

ex_var <- summary(d.pr)$importance[2, ]
xlab_pca <- paste0("PC1 (", round(ex_var[1], 3) * 100, "%)")
ylab_pca <- paste0("PC2 (", round(ex_var[2], 3) * 100, "%)")

pca_country <- tibble(x = d.pr$x[, 1], y = d.pr$x[, 2]) %>%
  bind_cols(metadata %>% select(country, category)) %>%
  mutate(
    country_label = case_when(
      country == "Democratic Republic of the Congo" ~ "Dem. Rep. Congo",
      country == "Republic of Congo"                ~ "Rep. Congo",
      country == "Central African Republic"         ~ "Central African Rep.",
      country == "United States"                    ~ "USA",
      country == "United Kingdom"                   ~ "UK",
      TRUE ~ country
    ),
    Income = factor(category, levels = income_levels)
  ) %>%
  group_by(country, country_label, Income) %>%
  summarise(
    x.mean = mean(x), y.mean = mean(y), n = n(),
    x.se = sd(x) / sqrt(n), y.se = sd(y) / sqrt(n),
    .groups = "drop"
  )

# Country labels and bold income-category labels (at the centroid of each
# category's countries) are repelled together, so that neither overlaps the other.
# Category labels have no leader line and a white halo (bg.r = 0.15).
label_df <- bind_rows(
  pca_country %>%
    transmute(x.mean, y.mean, label = country_label, Income,
              face = "plain", text_size = 6, text_col = "black", seg_alpha = 1,
              halo = NA_character_),
  pca_country %>%
    group_by(Income) %>%
    summarise(x.mean = mean(x.mean), y.mean = mean(y.mean), .groups = "drop") %>%
    transmute(x.mean, y.mean, label = as.character(Income), Income,
              face = "bold", text_size = 7,
              text_col = income_colors[as.character(Income)], seg_alpha = 0,
              halo = "white")
)

rm(species_data, d.pr); invisible(gc())


# ==============================================================================
# 3. Plot
# ==============================================================================

p <- ggplot(pca_country,
            aes(x = x.mean, y = y.mean, fill = Income, color = Income)) +
  stat_ellipse(geom = "polygon", alpha = 0.1, linewidth = 0.3,
               linetype = "dashed", show.legend = FALSE) +
  geom_errorbar(aes(ymin = y.mean - y.se, ymax = y.mean + y.se),
                width = 0, linewidth = 0.25, show.legend = FALSE) +
  geom_errorbar(aes(xmin = x.mean - x.se, xmax = x.mean + x.se),
                width = 0, linewidth = 0.25, show.legend = FALSE) +
  geom_point(size = 2, shape = 21, color = "black", alpha = 0.8, stroke = 0.25) +
  geom_text_repel(data = label_df,
                  aes(label = label, fontface = face, size = text_size / .pt,
                      color = I(text_col), segment.alpha = seg_alpha,
                      bg.colour = I(halo)), bg.r = 0.15,
                  segment.size = 0.15, segment.colour = "black", box.padding = 0.25, min.segment.length = 0.2,
                  max.overlaps = Inf, force = 6, force_pull = 0.5, point.size = 2,
                  max.iter = 1e6, max.time = 30,
                  seed = 1, show.legend = FALSE) +
  scale_fill_manual(values = income_colors, drop = FALSE, guide = "none") +
  scale_color_manual(values = income_colors, drop = FALSE, guide = "none") +
  scale_size_identity() +
  labs(x = xlab_pca, y = ylab_pca) +
  theme_nature(base_size = 6) +
  theme(aspect.ratio = 1)

outfile <- "results/figures/Supplementary_Figure01_Income_PCA"
save_supp_figure(p, outfile, width = 120, height = 118)

cat("Done.\n")
