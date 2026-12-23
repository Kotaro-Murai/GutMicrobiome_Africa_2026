# ==============================================================================
# Script: FigS02_2_robustness_figure.R
# Author: Kotaro Murai
# Description: Robustness of the order-level Gastranaerophilales LMM
#              (Supplementary Figure 2).
#              a. Species-level (mOTU) LMMs (estimate, 95% CI, FDR).
#              b. Leave-one-study-out.
#              c. Leave-one-country-out.
#              b and c show units contributing >= 5% of the samples of any population group.
# Input: results/tables/Supplementary_Table_Robustness_Species_LMM.csv
#        results/tables/Supplementary_Table_Robustness_Leave_One_Out.csv
#        results/tables/Supplementary_Table_Robustness_Summary.csv
# Output: results/figures/Supplementary_Figure02_Robustness
# Run after: FigS02_1_robustness_models.R
# ==============================================================================

library(tidyverse)
library(patchwork)

source("scripts/00_plot_styles.R")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)


# ==============================================================================
# 0. Configuration
# ==============================================================================

MIN_GROUP_FRACTION <- 0.05    # leave-one-out units shown in the figure

contrast_labels <- c(
  "SSAvsInd" = "Sub-Saharan Africa vs Industrialized",
  "SSAvsONI" = "Sub-Saharan Africa vs Other Non-Industrialized"
)


# ==============================================================================
# 1. Load results
# ==============================================================================

motu_stats <- read_csv("results/tables/Supplementary_Table_Robustness_Species_LMM.csv", show_col_types = FALSE)
loo_res    <- read_csv("results/tables/Supplementary_Table_Robustness_Leave_One_Out.csv", show_col_types = FALSE) %>%
  rename(Left_Out = Excluded)
loso_res   <- loo_res %>% filter(Excluded_Unit == "Study") %>% select(-Excluded_Unit)
loco_res   <- loo_res %>% filter(Excluded_Unit == "Country") %>% select(-Excluded_Unit)

main_ref <- read_csv("results/tables/Supplementary_Table_Robustness_Summary.csv", show_col_types = FALSE) %>%
  filter(Analysis == "Main model") %>%
  transmute(contrast, estimate = Estimate_Min, contrast_label = contrast_labels[contrast])


# ==============================================================================
# 2. (a) Species-level (mOTU) LMMs
# ==============================================================================

species_plot_data <- motu_stats %>%
  filter(Passes_05_Screening) %>%
  mutate(motu_label = sprintf("%s (%s)", GTDB_Species, str_remove(mOTU_ID, "^(ext|meta|ref)_mOTU_v3_"))) %>%
  pivot_longer(
    c(starts_with("estimate_"), starts_with("lower.CL_"), starts_with("upper.CL_"), starts_with("FDR_")),
    names_to = c(".value", "contrast"), names_pattern = "(.*)_(SSAvs.*)"
  ) %>%
  mutate(motu_label = fct_reorder(motu_label, Conservative_Estimate))

n_motu <- n_distinct(species_plot_data$mOTU_ID)

species_plot_data <- species_plot_data %>%
  mutate(contrast_label = contrast_labels[contrast],
         Significant = factor(if_else(FDR < 0.05, "FDR < 0.05", "FDR \u2265 0.05"),
                              levels = c("FDR < 0.05", "FDR \u2265 0.05")))

# No order-level reference line: species- and order-level estimates are on
# different scales (the order-level response is the sum of all mOTUs).
p_species <- ggplot(species_plot_data, aes(x = estimate, y = motu_label)) +
  geom_vline(xintercept = 0, color = "gray50", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = lower.CL, xmax = upper.CL), height = 0.3, linewidth = 0.3) +
  geom_point(aes(fill = Significant), shape = 21, size = 1.2, stroke = 0.3) +
  scale_fill_manual(values = c("FDR < 0.05" = "black", "FDR \u2265 0.05" = "white"), name = NULL, drop = FALSE) +
  facet_wrap(~ contrast_label) +
  labs(x = "LMM estimate (95% CI)", y = NULL, title = "Species-level (mOTU) LMMs") +
  theme_nature(base_size = 6) +
  supp_strip_theme +
  theme(legend.position = "bottom")


# ==============================================================================
# 3. (b, c) Leave-one-out (forest plots of major units)
# ==============================================================================

# Same group colours as the main figures (00_plot_styles.R)
group_cols <- group_colors[c("Sub-Saharan Africa", "Other Non-Industrialized", "Industrialized")]

plot_leave_one_out <- function(df, title, unit_plural) {
  d <- df %>%
    filter(Max_Group_Fraction_Removed >= MIN_GROUP_FRACTION, !is.na(contrast)) %>%
    mutate(
      contrast_label = contrast_labels[contrast],
      Significant = factor(if_else(p.value < 0.05, "P < 0.05", "P \u2265 0.05"),
                           levels = c("P < 0.05", "P \u2265 0.05")),
      Main_Group = factor(Main_Group, levels = names(group_cols)),
      unit_label = sprintf("%s (n = %s)",
                           if (unit_plural == "studies")
                             if_else(Left_Out == "FijiCOMP", "Brito_2016",   # FijiCOMP (Brito et al. 2016)
                                     str_extract(Left_Out, "^.*?_\\d{4}")) else Left_Out,
                           prettyNum(Samples_Removed, big.mark = ","))
    ) %>%
    arrange(Main_Group, Max_Group_Fraction_Removed) %>%
    mutate(unit_label = factor(unit_label, levels = unique(unit_label)))

  ggplot(d, aes(x = estimate, y = unit_label, color = Main_Group)) +
    geom_vline(xintercept = 0, color = "gray50", linewidth = 0.25) +
    geom_vline(data = main_ref, aes(xintercept = estimate),
               linetype = "dashed", color = "gray40", linewidth = 0.25) +
    geom_errorbarh(aes(xmin = lower.CL, xmax = upper.CL), height = 0.3, linewidth = 0.3) +
    geom_point(aes(fill = Significant), shape = 21, size = 1.2, stroke = 0.3) +
    scale_color_manual(values = group_cols, name = "Main group of removed samples") +
    # Only levels present are shown (all leave-one-out fits may have P < 0.05)
    scale_fill_manual(values = c("P < 0.05" = "black", "P \u2265 0.05" = "white"), name = NULL) +
    guides(fill = guide_legend(order = 1, override.aes = list(color = "black")),
           color = guide_legend(order = 2)) +
    scale_x_continuous(limits = c(0, NA)) +
    facet_wrap(~ contrast_label) +
    labs(
      x = "LMM estimate (95% CI)", y = NULL,
      title = sprintf("%s: %s contributing \u2265%.0f%% of any group",
                      title, unit_plural, MIN_GROUP_FRACTION * 100)
    ) +
    theme_nature(base_size = 6) +
    supp_strip_theme +
    theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"))
}

p_loso <- plot_leave_one_out(loso_res, "Leave-one-study-out", "studies")
p_loco <- plot_leave_one_out(loco_res, "Leave-one-country-out", "countries")


# ==============================================================================
# 4. Combine and save
# ==============================================================================

n_shown <- function(df) n_distinct(df$Left_Out[df$Max_Group_Fraction_Removed >= MIN_GROUP_FRACTION])

p_robust <- p_species / p_loso / p_loco +
  plot_layout(heights = c(n_motu, n_shown(loso_res), n_shown(loco_res))) +
  plot_annotation(tag_levels = "a") &
  supp_tag_theme

outfile <- "results/figures/Supplementary_Figure02_Robustness"
save_supp_figure(p_robust, outfile, width = 180, height = 220)

cat("Done!\n")
