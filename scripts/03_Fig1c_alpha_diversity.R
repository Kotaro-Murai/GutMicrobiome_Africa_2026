# ==============================================================================
# Script: 03_Fig1c_alpha_diversity.R
# Author: Kotaro Murai
# Description: Alpha diversity (observed species, Shannon index) by population
#              group with pairwise Wilcoxon tests (Figure 1c), and effect sizes
#              (Cliff's delta with 95% CI).
# Input: data/metalog_motus3_processed.tsv.gz, data/metadata_with_groups_processed.tsv.gz
# Output: results/figures/Figure1c_Alpha_Diversity
#         results/tables/Supplementary_Table_Alpha_Diversity_Effect_Sizes.csv
# ==============================================================================

# Load libraries
library(tidyverse)
library(vegan)
library(ggpubr)
library(patchwork)

# Load custom plot styles
source("scripts/00_plot_styles.R")

# Create output directories if they don't exist
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Load Data ---
cat("Loading data...\n")
Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)

# Load abundance table and set row names to sample IDs for vegan
mat <- read_tsv("data/metalog_motus3_processed.tsv.gz") %>%
  column_to_rownames(var = "rowname")

# Drop the mOTUs unassigned bin "-1" (not a species)
if ("-1" %in% colnames(mat)) mat <- mat[, colnames(mat) != "-1"]

# Load pre-grouped metadata from Step 02
metadata <- read_tsv("data/metadata_with_groups_processed.tsv.gz", show_col_types = FALSE)

# Enforce the group order: Africa -> Non-Ind -> Ind
metadata$Analysis_Group <- factor(
  metadata$Analysis_Group,
  levels = c("Sub-Saharan Africa", "Other Non-Industrialized", "Industrialized")
)

# --- 2. Calculate Alpha Diversity ---
cat("Calculating Alpha Diversity...\n")

abundance_threshold <- 1e-4

# Calculate diversity indices
alpha_div <- tibble(
  sample_alias = rownames(mat),
  shannon = diversity(mat, index = "shannon"), # Shannon Index
  observed = rowSums(mat > abundance_threshold) # Richness (Observed species with 1e-4 threshold)
  )

# Merge with metadata
df_analysis <- metadata %>%
  left_join(alpha_div, by = "sample_alias")

# --- 3. Plotting Setup ---
cat("Plotting...\n")

# Define comparison pairs based on the factor levels
my_comparisons <- list(
  c("Sub-Saharan Africa", "Other Non-Industrialized"),
  c("Other Non-Industrialized", "Industrialized"),
  c("Sub-Saharan Africa", "Industrialized")
)

# Custom function to create polished boxplots
create_boxplot <- function(data, y_col, y_label) {
  ggplot(data, aes(x = Analysis_Group, y = .data[[y_col]], fill = Analysis_Group)) +

    # Jittered points for individual samples
    geom_jitter(width = 0.2, alpha = 0.1, size = 0.05, color = "grey50") +
    geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "black", lwd = 0.25) +

    # Statistical testing: Wilcoxon rank-sum test with Bonferroni correction
    stat_compare_means(
      comparisons = my_comparisons,
      method = "wilcox.test",
      p.adjust.method = "bonferroni",
      label = "p.signif",             # Asterisks
      vjust = 0.5,
      size = 2,
      tip.length = 0.01,
      step.increase = 0.08
    ) +

    # Apply global colors from 00_plot_styles.R
    scale_fill_manual(values = group_colors) +

    # Wrap x-axis labels
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 10)) +

    # Expand upper y-axis margin to prevent asterisk cutoff
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +

    labs(x = NULL, y = y_label) +

    # Apply global theme and override specific elements
    theme_nature(base_size = 6) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 5.5, lineheight = 0.9),
      panel.grid.major.x = element_blank()
    )
}

# Generate individual plots
p1 <- create_boxplot(df_analysis, "observed", "Observed Species")
p2 <- create_boxplot(df_analysis, "shannon", "Shannon Index")

# Combine plots using patchwork
p_combined <- p1 / p2

# --- 4. Save Output ---
filename_base <- "results/figures/Figure1c_Alpha_Diversity"

ggsave(paste0(filename_base, ".pdf"), p_combined, width = 60, height = 80, units = "mm", useDingbats = FALSE)
ggsave(paste0(filename_base, ".png"), p_combined, width = 60, height = 80, units = "mm", bg = "white")

cat(sprintf("Successfully saved plots to %s(.pdf/.png)\n", filename_base))

# --- 5. Effect Sizes with 95% CI ---
# For each pairwise Wilcoxon comparison shown in Figure 1c:
#   - Cliff's delta (= 2 * AUC - 1; P(X > Y) - P(X < Y)), 95% CI from the
#     DeLong/placement-value variance of the AUC (Wald interval)
#   - Raw and Bonferroni-adjusted Wilcoxon P-values (3 comparisons per index)
# Positive values indicate higher diversity in Group 1.
cat("Calculating effect sizes...\n")
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

cliffs_delta_ci <- function(x, y, conf.level = 0.95) {
  n1 <- length(x); n2 <- length(y)
  r_all <- rank(c(x, y))
  # Placement values (ties counted as 0.5)
  v10 <- (r_all[1:n1] - rank(x)) / n2           # P(Y < x_i)
  v01 <- 1 - (r_all[n1 + (1:n2)] - rank(y)) / n1 # P(X > y_j)
  auc <- mean(v10)
  se_auc <- sqrt(var(v10) / n1 + var(v01) / n2)
  z <- qnorm(1 - (1 - conf.level) / 2)
  c(delta = 2 * auc - 1,
    lower = max(-1, 2 * (auc - z * se_auc) - 1),
    upper = min( 1, 2 * (auc + z * se_auc) - 1))
}

fmt_median_iqr <- function(v) {
  q <- quantile(v, c(0.25, 0.5, 0.75), na.rm = TRUE)
  sprintf("%.2f (%.2f-%.2f)", q[2], q[1], q[3])
}

indices <- c("Observed species" = "observed", "Shannon index" = "shannon")

effect_size_table <- map_dfr(names(indices), function(idx_label) {
  col <- indices[[idx_label]]
  map_dfr(my_comparisons, function(pair) {
    x <- df_analysis[[col]][df_analysis$Analysis_Group == pair[1]]
    y <- df_analysis[[col]][df_analysis$Analysis_Group == pair[2]]
    x <- x[!is.na(x)]; y <- y[!is.na(y)]

    wt <- wilcox.test(x, y)
    cd <- cliffs_delta_ci(x, y)

    tibble(
      Index = idx_label,
      Group1 = pair[1],
      Group2 = pair[2],
      N_Group1 = length(x),
      N_Group2 = length(y),
      Median_IQR_Group1 = fmt_median_iqr(x),
      Median_IQR_Group2 = fmt_median_iqr(y),
      Cliffs_Delta = unname(cd["delta"]),
      Cliffs_Delta_CI95_Lower = unname(cd["lower"]),
      Cliffs_Delta_CI95_Upper = unname(cd["upper"]),
      P_Wilcoxon = wt$p.value
    )
  }) %>%
    mutate(P_Bonferroni = p.adjust(P_Wilcoxon, method = "bonferroni"))
})

write_csv(effect_size_table, "results/tables/Supplementary_Table_Alpha_Diversity_Effect_Sizes.csv")
print(effect_size_table, n = Inf, width = Inf)
