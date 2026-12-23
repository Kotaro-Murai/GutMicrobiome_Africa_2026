# ==============================================================================
# Script: 12_Fig3cd_host_factors_diet.R
# Description: Associations of Gastranaerophilales with
#              (1) age, sex and BMI (linear mixed model) and diseases (within-study
#              case-control comparison per disease) (Figure 3c, Supplementary Figure 6);
#              (2) national diet (Spearman correlation of country prevalence with FAOSTAT
#              food supply): metagenome (Figure 3d) and 16S rRNA (Supplementary Figure 7).
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
#        data/FAOSTAT.food_g_capita_day.11-14-2025.tsv
#        results/tables/Supplementary_Table05_Country_Prevalence.csv (from 09)
#        results/tables/Supplementary_Table11_16S_Country_Prevalence.csv (from 10)
# Output: results/figures/Figure3_cd_combined
#         results/figures/Supplementary_Figure06_Disease_by_Study, Supplementary_Figure07_Diet_16S
#         results/tables/Supplementary_Table12_Disease_Models.csv
#         results/tables/Supplementary_Table13_Diet_Correlations.csv
#         results/tables/Supplementary_Table_Disease_by_Study.csv
# Run after: 09_Fig3a_prevalence_map_metagenome.R, 10_Fig3a_prevalence_map_16s.R
# ==============================================================================

library(tidyverse)
library(data.table)
library(lmerTest)
library(broom)
library(broom.mixed)
library(ggplot2)
library(patchwork)

# Load custom plot styles
source("scripts/00_plot_styles.R")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# --- Define Colors ---
forest_colors <- c(
  "Physiology" = "#34495E",
  "Disease" = "#7F8C8D"
)
tidy_col <- c("Metagenome" = "#cbd5e8", "16S rRNA" = "#CCBE93")

# ==============================================================================
# PART 1: LMM Forest Plot (Figure 3c)
# ==============================================================================
# --- 1. Load Data ---
cat("Loading data for LMM...\n")
d_raw_dt <- data.table::fread("data/metalog_motus3_processed.tsv.gz")
d_raw <- d_raw_dt %>% data.frame(check.names = FALSE)
rownames(d_raw) <- d_raw[, 1]
d_raw <- d_raw[, -1]

metadata <- read_tsv("data/metadata_with_groups_processed.tsv.gz", show_col_types = FALSE)
md_tax <- data.table::fread("data/mOTUs_3.0.0_GTDB_tax.tsv.gz") %>% data.frame(check.names = FALSE)

# --- 2. GTDB Order level aggregation ---
cat("Aggregating to GTDB Order level...\n")
colnames(d_raw) <- if_else(
  str_detect(colnames(d_raw), "\\["),
  str_extract(colnames(d_raw), "(?<=\\[)[^\\[\\]]+(?=\\]$)"),
  colnames(d_raw)
)
if("-1" %in% colnames(d_raw)) d_raw <- d_raw[, -which(colnames(d_raw) == "-1")]

md2 <- md_tax %>% filter(id %in% colnames(d_raw)) %>% arrange(match(id, colnames(d_raw)))
d_agg <- t(rowsum(t(d_raw), group = md2$order)) %>% data.frame(check.names = FALSE)

target_taxon <- "o__Gastranaerophilales"
if(!target_taxon %in% colnames(d_agg)) stop("Target taxon not found!")

d_target <- d_agg %>%
  select(abundance = all_of(target_taxon)) %>%
  rownames_to_column("rowname") %>%
  mutate(log10_abundance = log10(abundance + 1E-4))

# --- 3. Prepare analysis dataframe ---
cat("Preparing analysis dataframe...\n")

analysis_df <- metadata %>%
  select(rowname = sample_alias, country, region, study, subject_id, timepoint,
         disease, age, sex, bmi, Analysis_Group) %>%
  inner_join(d_target, by = "rowname") %>%
  mutate(
    disease = replace_na(disease, "Control"),
    # subject_id is unique only within a study; a missing subject_id
    # (Maghini_2025_women_Africa, no cases) is treated as one sample per subject
    subject = paste(study, coalesce(subject_id, rowname), sep = "::"),

    # Standardize continuous variables (Z-score)
    age_z = as.numeric(scale(as.numeric(age))[,1]),
    bmi_z = as.numeric(scale(as.numeric(bmi))[,1]),

    sex = factor(sex),
    geo_group = factor(Analysis_Group, levels = c("Industrialized", "Other Non-Industrialized", "Sub-Saharan Africa"))
  )

# --- 4. Physiology LMM (age, sex, BMI) ---
cat("Running physiology LMM...\n")

df_physio <- analysis_df %>% filter(!is.na(bmi_z) & !is.na(age_z) & !is.na(sex))
res_physio <- tryCatch({
  lmer(log10_abundance ~ age_z + sex + bmi_z + geo_group + (1|study) + (1|country), data = df_physio) %>%
    tidy(effects = "fixed", conf.int = TRUE) %>%
    filter(!str_detect(term, "Intercept|geo_group"))
}, error = function(e) { cat("Error in physiology model:", e$message, "\n"); NULL })

physio_df <- res_physio %>%
  mutate(
    FDR = p.adjust(p.value, method = "BH"),
    term_clean = case_when(
      term == "age_z" ~ "Age (per 1 SD)",
      term == "bmi_z" ~ "BMI (per 1 SD)",
      str_detect(term, "sexmale") ~ "Sex (Male vs Female)",
      TRUE ~ term
    )
  )

# --- 5. Case-control analysis per disease ---
# For each disease, cases are compared with controls of the same studies:
#   log10_abundance ~ case + study
# Studies are used when they contain >= MIN_STUDY_ARM cases and controls;
# diseases are analysed when they have > MIN_DISEASE_ARM cases and controls in total.
# Repeated samples: one sample per subject (earliest timepoint; NA timepoint last;
# ties by sample name), selected before case/control assignment so that each
# subject enters a comparison once and in one arm only. Counts are subjects.
cat("Running case-control models per disease...\n")

MIN_STUDY_ARM   <- 10
MIN_DISEASE_ARM <- 50

disease_input_df <- analysis_df %>%
  arrange(subject, is.na(timepoint), timepoint, rowname) %>%
  distinct(subject, .keep_all = TRUE)
cat("Disease analysis: ", nrow(analysis_df), " samples -> ", nrow(disease_input_df),
    " subjects (first sample per subject)\n", sep = "")

study_controls <- disease_input_df %>% filter(disease == "Control") %>% count(study, name = "n_controls")

eligible_studies <- disease_input_df %>%
  filter(disease != "Control") %>%
  count(disease, study, name = "n_cases") %>%
  inner_join(study_controls, by = "study") %>%
  filter(n_cases >= MIN_STUDY_ARM, n_controls >= MIN_STUDY_ARM)

eligible_diseases <- eligible_studies %>%
  group_by(disease) %>%
  summarise(N_Studies = n(), N_Cases = sum(n_cases), N_Controls = sum(n_controls), .groups = "drop") %>%
  filter(N_Cases > MIN_DISEASE_ARM, N_Controls > MIN_DISEASE_ARM)

case_control_df <- eligible_studies %>%
  filter(disease %in% eligible_diseases$disease) %>%
  select(case_disease = disease, study) %>%
  inner_join(disease_input_df, by = "study", relationship = "many-to-many") %>%
  filter(disease == "Control" | disease == case_disease) %>%
  mutate(case = as.integer(disease == case_disease))

fit_case_control <- function(dat) {
  if (n_distinct(dat$log10_abundance) == 1) return(tibble(Note = "Not detected in any sample"))
  f <- if (n_distinct(dat$study) > 1) log10_abundance ~ case + study else log10_abundance ~ case
  tidy(lm(f, data = dat), conf.int = TRUE) %>%
    filter(term == "case") %>%
    select(estimate, std.error, statistic, p.value, conf.low, conf.high)
}

disease_df <- case_control_df %>%
  group_by(disease = case_disease) %>%
  group_modify(~ fit_case_control(.x)) %>%
  ungroup() %>%
  left_join(eligible_diseases, by = "disease") %>%
  mutate(FDR = p.adjust(p.value, method = "BH"))

# Per-study case-control comparisons (Supplementary Figure)
per_study_df <- case_control_df %>%
  group_by(disease = case_disease, study) %>%
  group_modify(~ bind_cols(
    tibble(N_Cases = sum(.x$case == 1), N_Controls = sum(.x$case == 0)),
    fit_case_control(.x)
  )) %>%
  ungroup()

print(disease_df %>% select(disease, N_Studies, N_Cases, N_Controls, estimate, p.value, FDR) %>% arrange(estimate), n = Inf)

# --- 6. Plotting Forest Plot ---
plot_df <- bind_rows(
  physio_df %>% mutate(category = "Physiology"),
  disease_df %>% filter(!is.na(estimate)) %>% mutate(category = "Disease", term_clean = disease)
) %>%
  mutate(
    ast = case_when(
      FDR < 0.001 ~ "***",
      FDR < 0.01 ~ "**",
      FDR < 0.05 ~ "*",
      TRUE ~ ""
    ),
    category = factor(category, levels = c("Physiology", "Disease")),
    plot_color = category
  ) %>%
  arrange(category, estimate) %>%
  mutate(term_clean = factor(term_clean, levels = unique(term_clean)))

p_forest <- ggplot(plot_df, aes(x = term_clean, y = estimate, color = plot_color)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.25) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2, linewidth = 0.25) +
  geom_point(size = 1.5) +
  geom_text(aes(label = ast,
                y = ifelse(estimate > 0, conf.high + 0.05, conf.low - 0.05)),
            vjust = ifelse(plot_df$estimate > 0, 0, 1),
            hjust = 0.5, size = 6 / .pt, color = "black", show.legend = FALSE) +

  facet_grid(. ~ category, scales = "free_x", space = "free_x") +
  # Space below for asterisks of negative estimates (e.g. Liver cirrhosis)
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  scale_color_manual(values = forest_colors) +
  coord_cartesian(clip = "off") +

  labs(title = NULL, y = "Estimate", x = NULL) +
  theme_nature() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.text.x = element_text(size = 6, color = "black", margin = margin(t = 2, b = 2)),
    strip.background = element_rect(fill = "gray90", color = "gray60", linewidth = 0.25),
    panel.border = element_rect(color = "gray60", fill = NA, linewidth = 0.25),
    panel.grid.major.x = element_blank(),
    panel.spacing = unit(2, "mm")
  )

# --- 7. Supplementary Figure 6: per-study effect sizes ---
# Same effect size as Figure 3c (case coefficient), estimated within each study.
cat("Generating per-study case-control Supplementary Figure...\n")

plot_diseases <- as.character(plot_df$term_clean[plot_df$category == "Disease"])

study_forest_df <- per_study_df %>%
  filter(disease %in% plot_diseases, !is.na(estimate)) %>%
  # Studies are labelled Author_Year.
  # Studies without author/year in the Metalog name keep the accession only;
  # the two Boktor_2022 cohorts (RUMC, TBC) become Boktor_2022a / Boktor_2022b.
  mutate(study_label = case_when(
    study == "Boktor_2022_PD_RUMC" ~ "Boktor_2022a",
    study == "Boktor_2022_PD_TBC"  ~ "Boktor_2022b",
    str_detect(study, "^PRJ")      ~ str_extract(study, "^PRJ[A-Z]+\\d+"),
    TRUE                           ~ str_extract(study, "^.*?_\\d{4}")
  ))
stopifnot(!anyNA(study_forest_df$study_label),
          !anyDuplicated(distinct(study_forest_df, disease, study_label, study) %>% select(disease, study_label)))

# Split diseases (alphabetical) into rows of similar width (number of studies)
disease_rows <- eligible_diseases %>%
  filter(disease %in% plot_diseases) %>%
  arrange(disease) %>%
  mutate(row = ceiling(cumsum(N_Studies) / (sum(N_Studies) / 3) - 1e-9))

plot_study_row <- function(r) {
  d <- study_forest_df %>% filter(disease %in% disease_rows$disease[disease_rows$row == r])
  # Panel width follows the number of studies, with a minimum so that disease names fit
  panel_widths <- d %>% count(disease) %>% arrange(disease) %>% pull(n) %>% pmax(3.5)
  ggplot(d, aes(x = study_label, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.25) +
    geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.3, linewidth = 0.25,
                  color = forest_colors[["Disease"]]) +
    geom_point(size = 1, color = forest_colors[["Disease"]]) +
    facet_grid(~ disease, scales = "free_x",
               # wrap at spaces and hyphens (e.g. Vogt-Koyanagi-Harada)
               labeller = labeller(disease = function(x) str_replace_all(str_wrap(str_replace_all(x, "-", "- "), 12), "- ", "-"))) +
    ggh4x::force_panelsizes(cols = panel_widths) +
    labs(x = NULL, y = "Estimate") +
    theme_nature(base_size = 6) +
    supp_strip_theme +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      strip.text = element_text(size = 6, margin = margin(t = 1, b = 1)),
      strip.clip = "off",
      panel.border = element_rect(color = "gray60", fill = NA, linewidth = 0.25),
      panel.grid.major.y = element_line(color = "gray80", linetype = "dotted", linewidth = 0.15),
      panel.spacing = unit(0.8, "mm")
    )
}

p_study <- wrap_plots(map(sort(unique(disease_rows$row)), plot_study_row), ncol = 1)

save_supp_figure(p_study, "results/figures/Supplementary_Figure06_Disease_by_Study", width = 180, height = 165)

# ==============================================================================
# PART 2: FAOSTAT Food Correlation Barplots (Figure 3d & Supplementary)
# ==============================================================================
cat("Calculating FAOSTAT diet correlations...\n")

## Function to calculate correlation
calc_faostat_cor <- function(d){
  res <- list()

  md <- read.delim("data/FAOSTAT.food_g_capita_day.11-14-2025.tsv", row.names = 1, check.names = F) %>% t() %>% data.frame(check.names = F)
  rownames(md) <- rownames(md) %>% str_replace_all("\\.", " ") %>% str_squish()
  rownames(md) <- rownames(md) %>%
    str_replace("^C.{1,3}te d Ivoire$", "Cote d'Ivoire") %>%   # any encoding of "ô"
    str_replace("^Guinea Bissau$", "Guinea-Bissau") %>%
    str_replace("^Congo$", "Republic of Congo")       # FAOSTAT "Congo" = Republic of Congo; DRC is absent from this file

  keep1 <- rownames(md) %in% d$country
  keep2 <- d$country %in% rownames(md)

  md <- md[keep1, ]
  d <- d[keep2, ]

  md <- md[order(rownames(md)), ]
  d <- d[order(d$country), ]

  ## Spearman correlation
  res_test <- psych::corr.test(d[, 2], md, method = "spearman")
  df <- data.frame(r = t(res_test$r), p = t(res_test$p)) %>%
    rownames_to_column("diet") %>%
    filter(!is.na(r)) %>%
    arrange(-r)

  df$fdr <- df$p %>% p.adjust(method = "fdr")
  df <- df %>%
    mutate(
      ast = case_when(
        fdr < 0.001 ~ "***",
        fdr < 0.01 ~ "**",
        fdr < 0.05 ~ "*",
        fdr < 0.1  ~ "+",
        TRUE       ~ ""
      )
    )
  df$n <- nrow(d)

  res[[1]] <- df
  res[[2]] <- md %>% rownames_to_column("country") %>% gather("key", "value", -country) %>% left_join(d, by = "country")

  return(res)
}

## Run correlation analysis (countries with > 20 samples in both datasets)
read_country_prevalence <- function(file) {
  if (!file.exists(file)) stop(file, " not found. Run 09_Fig3a_prevalence_map_metagenome.R and 10_Fig3a_prevalence_map_16s.R first.")
  read_csv(file, show_col_types = FALSE) %>%
    transmute(country = Country,
              prevalence = Positive_Samples / Total_Samples,
              n = Total_Samples) %>%
    as.data.frame()  # calc_faostat_cor() uses d[, 2] as a vector
}
d_metag <- read_country_prevalence("results/tables/Supplementary_Table05_Country_Prevalence.csv") %>%
  filter(n > 20)
cor.metag <- calc_faostat_cor(d_metag)
df_metag <- cor.metag[[1]] %>% mutate(data = "Metagenome")

d_16s <- read_country_prevalence("results/tables/Supplementary_Table11_16S_Country_Prevalence.csv") %>%
  filter(n > 20)
cor.16s <- calc_faostat_cor(d_16s)
df_16s <- cor.16s[[1]] %>% mutate(data = "16S rRNA")

# Figure 3d: positive correlations with FDR < 0.1
diet.list.metag <- df_metag %>% filter(ast != "" & r > 0) %>% pull(diet)

# --- Figure 3d (metagenome) ---
plot_df_metag <- df_metag %>% filter(diet %in% diet.list.metag)

p_diet_main <- ggplot(plot_df_metag, aes(x = reorder(diet, -r), y = r, fill = data)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.25, width = 0.7) +
  geom_text(aes(label = ast), size = 6 / .pt, vjust = -0.5) +
  scale_fill_manual(values = tidy_col["Metagenome"]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(y = "Spearman's Correlation", x = NULL) +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

# --- Supplementary Figure 7 (16S rRNA; FDR < 0.1, both directions) ---
plot_df_16s <- df_16s %>% filter(ast != "")

p_diet_supp <- ggplot(plot_df_16s, aes(x = reorder(diet, -r), y = r, fill = data)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.25, width = 0.7) +
  geom_text(aes(label = ast, y = r, vjust = ifelse(r > 0, -0.5, 1.5)),
            size = 2.5) +
  scale_fill_manual(values = tidy_col["16S rRNA"]) +
  scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(y = "Spearman's Correlation", x = NULL, title = "16S rRNA") +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    legend.position = "none"
  )
save_supp_figure(p_diet_supp, "results/figures/Supplementary_Figure07_Diet_16S", width = 180, height = 80)

# ==============================================================================
# PART 3: Combine Plots (Figure 3c and 3d)
# ==============================================================================
cat("Combining Figure 3c and Figure 3d...\n")

combined_plot <- p_forest + p_diet_main +
  plot_layout(widths = c(2, 1))

# cairo_pdf keeps hyphens in disease names (pdf() prints them as minus signs)
ggsave("results/figures/Figure3_cd_combined.pdf",
       plot = combined_plot,
       width = 180,
       height = 60,
       units = "mm", device = cairo_pdf)
ggsave("results/figures/Figure3_cd_combined.png",
       plot = combined_plot,
       width = 180,
       height = 60,
       units = "mm", dpi = 300, bg = "white")

cat("Successfully saved Combined Figure 3cd and Supplementary Figure!\n")

# ==============================================================================
# PART 4: Supplementary Table 12 (Results for Figure 3c)
# ==============================================================================
cat("Generating Supplementary Table 12...\n")

supp_table_12 <- bind_rows(
  physio_df %>%
    transmute(Model_Category = "Physiology (LMM, age + sex + BMI + Analysis_Group + (1|study) + (1|country))",
              Variable = term_clean, Estimate = estimate, Conf_Low = conf.low, Conf_High = conf.high,
              Std_Error = std.error, T_statistic = statistic, P_value = p.value, FDR),
  disease_df %>%
    transmute(Model_Category = "Disease (case-control, lm: case + study; one sample per subject)",
              Variable = disease, N_Studies, N_Cases, N_Controls, Estimate = estimate,
              Conf_Low = conf.low, Conf_High = conf.high, Std_Error = std.error,
              T_statistic = statistic, P_value = p.value, FDR)
) %>%
  arrange(Model_Category, desc(Estimate))

supp_table_per_study <- per_study_df %>%
  transmute(Disease = disease, Study = study, N_Cases, N_Controls,
            Estimate = estimate, Conf_Low = conf.low, Conf_High = conf.high, P_value = p.value) %>%
  arrange(Disease, Study)
write_csv(supp_table_per_study, "results/tables/Supplementary_Table_Disease_by_Study.csv")

write_csv(supp_table_12, "results/tables/Supplementary_Table12_Disease_Models.csv")

cat("Supplementary Table 12 saved successfully!\n")

# ==============================================================================
# PART 5: Supplementary Table 13 (Diet Correlations: Metagenome & 16S)
# ==============================================================================
cat("Generating Supplementary Table 13...\n")

supp_table_13 <- full_join(
  df_metag %>%
    select(Diet = diet,
           r_Metagenome = r,
           P_value_Metagenome = p,
           FDR_Metagenome = fdr,
           N_Metagenome = n,
           Significance_Metagenome = ast),

  df_16s %>%
    select(Diet = diet,
           r_16S = r,
           P_value_16S = p,
           FDR_16S = fdr,
           N_16S = n,
           Significance_16S = ast),

  by = "Diet"
) %>%
  mutate(
    across(where(is.numeric), ~ round(.x, 4))
  ) %>%
  arrange(desc(r_Metagenome))

write_csv(supp_table_13, "results/tables/Supplementary_Table13_Diet_Correlations.csv")

cat("Supplementary Table 13 saved successfully!\n")
