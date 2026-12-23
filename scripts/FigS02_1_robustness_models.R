# ==============================================================================
# Script: FigS02_1_robustness_models.R
# Author: Kotaro Murai
# Description: Sensitivity analyses of the order-level Gastranaerophilales LMM
#              (same model as 08_Fig2d_higher_rank_lmm.R). Population groups are kept fixed.
#              1. Random-effect variance components of the main model.
#              2. Species-level (mOTU) LMM results from 05, and the order-level model after
#              excluding the most enriched, most abundant or rare mOTUs.
#              3. Leave-one-study-out.
#              4. Leave-one-country-out.
#              The figure is drawn by FigS02_2_robustness_figure.R.
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
#        results/tables/lmm_results_species_full.csv, lmm_results_species_wide.csv
# Output: results/tables/Supplementary_Table_Robustness_RandomEffect_Variance.csv
#         results/tables/Supplementary_Table_Robustness_RandomEffect_Structure.csv
#         results/tables/Supplementary_Table_Robustness_Species_LMM.csv
#         results/tables/Supplementary_Table_Robustness_Species_Exclusion.csv
#         results/tables/Supplementary_Table_Robustness_Leave_One_Out.csv
#         results/tables/Supplementary_Table_Robustness_Summary.csv
# Run after: 05_Fig2a_species_lmm.R
# ==============================================================================

library(tidyverse)
library(data.table)
library(lmerTest)
library(emmeans)
library(future)
library(furrr)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

set.seed(1)


# ==============================================================================
# 0. Configuration
# ==============================================================================

TARGET_TAXON        <- "o__Gastranaerophilales"
PSEUDO_COUNT        <- 1E-4
DETECTION_THRESHOLD <- 1E-4    # same as 09 (prevalence)
TOP_K_ENRICHED      <- c(1, 3, 5, 10)
TOP_K_ABUNDANT      <- c(1, 3, 5)
RARE_PREVALENCE     <- c(0.01, 0.05)   # max prevalence across Analysis_Groups
MIN_GROUP_FRACTION  <- 0.05    # leave-one-out units shown in the figure


# ==============================================================================
# 1. Load data
# ==============================================================================

cat("Loading data...\n")
Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)

metadata <- read_tsv("data/metadata_with_groups_processed.tsv.gz", show_col_types = FALSE)

species_data <- read_tsv("data/metalog_motus3_processed.tsv.gz", show_col_types = FALSE) %>%
  column_to_rownames(var = "rowname")

stopifnot(identical(rownames(species_data), metadata$sample_alias))

taxa_data <- read_tsv("data/mOTUs_3.0.0_GTDB_tax.tsv.gz", show_col_types = FALSE)
if(!"id" %in% colnames(taxa_data)) colnames(taxa_data)[1] <- "id"

# --- Gastranaerophilales mOTUs ---
target_mapping <- tibble(original_col = colnames(species_data)) %>%
  mutate(id = str_extract(original_col, "(?<=\\[)[^\\[\\]]+(?=\\][^\\[]*$)")) %>%
  left_join(taxa_data, by = "id") %>%
  filter(order == TARGET_TAXON)

target_abund <- as.matrix(species_data[, target_mapping$original_col, drop = FALSE])
rm(species_data); gc()

cat("Gastranaerophilales mOTUs:", ncol(target_abund), "\n")

# --- Model metadata (same as 05 / 08) ---
model_metadata <- metadata %>%
  select(sample_alias, country, study, disease, Analysis_Group) %>%
  mutate(
    Analysis_Group = factor(Analysis_Group, levels = c("Industrialized", "Other Non-Industrialized", "Sub-Saharan Africa")),
    disease = replace_na(disease, "Control")
  )

major_diseases <- model_metadata %>%
  count(disease) %>%
  filter(n >= 100 | disease == "Control") %>%
  pull(disease)

model_metadata <- model_metadata %>%
  mutate(
    disease_group = if_else(disease %in% major_diseases, disease, "Other"),
    disease_group = relevel(factor(disease_group), ref = "Control")
  )


# ==============================================================================
# 2. Model fitting function
# ==============================================================================

contrast_list <- list(
  SSAvsONI = c(0, -1, 1),
  SSAvsInd = c(-1, 0, 1)
)

# Fit the main LMM and return SSA contrasts (estimate, SE, 95% CI, p).
# With n > 3000, emmeans uses asymptotic inference, as in 05 / 08.
fit_lmm <- function(y, dat, return_model = FALSE) {
  dat$log10_abundance <- log10(y + PSEUDO_COUNT)
  dat <- droplevels(dat)

  tryCatch({
    suppressMessages({
      model <- lmer(log10_abundance ~ Analysis_Group + disease_group + (1 | study) + (1 | country),
                    data = dat)
      emm <- emmeans(model, ~ Analysis_Group, lmer.df = "satterthwaite")
      res <- as.data.frame(summary(contrast(emm, method = contrast_list), infer = TRUE)) %>%
        rename(any_of(c(lower.CL = "asymp.LCL", upper.CL = "asymp.UCL"))) %>%
        transmute(contrast, estimate, SE, lower.CL, upper.CL, p.value) %>%
        mutate(singular = isSingular(model), n_samples = nrow(dat))
    })
    if (return_model) list(result = res, model = model) else res
  }, error = function(e) {
    message("Model failed: ", conditionMessage(e))
    NULL
  })
}


# ==============================================================================
# 3. Main model and random-effect variance components
# ==============================================================================

cat("Fitting main model...\n")

order_abundance <- rowSums(target_abund)
main_fit <- fit_lmm(order_abundance, model_metadata, return_model = TRUE)
main_res <- main_fit$result
print(main_res)

re_structure <- tibble(
  Item = c("Samples", "Studies", "Countries",
           "Studies spanning >1 country", "Countries with >1 study"),
  Value = c(
    nrow(model_metadata),
    n_distinct(model_metadata$study),
    n_distinct(model_metadata$country),
    sum(table(distinct(model_metadata, study, country)$study) > 1),
    sum(table(distinct(model_metadata, study, country)$country) > 1)
  )
)

var_comp <- as.data.frame(VarCorr(main_fit$model)) %>%
  transmute(
    Component = recode(grp, "study" = "Study (random intercept)",
                       "country" = "Country (random intercept)",
                       "Residual" = "Residual"),
    Variance = vcov,
    SD = sdcor
  ) %>%
  mutate(Proportion_of_Total = Variance / sum(Variance))

print(re_structure)
print(var_comp)

write_csv(var_comp, "results/tables/Supplementary_Table_Robustness_RandomEffect_Variance.csv")
write_csv(re_structure, "results/tables/Supplementary_Table_Robustness_RandomEffect_Structure.csv")


# ==============================================================================
# 4. Robustness to taxonomic aggregation
# ==============================================================================

# --- 4.1 Species-level (mOTU) statistics ---
# Species-level LMMs are taken from 05_Fig2a_species_lmm.R (same model;
# FDR = BH over all screened species, as in Supplementary Table 3).
# Only mOTUs passing the screening of 05 have LMM results.
cat("Loading species-level LMM results from 05...\n")

lmm_05_full <- read_csv("results/tables/lmm_results_species_full.csv", show_col_types = FALSE)
lmm_05_wide <- read_csv("results/tables/lmm_results_species_wide.csv", show_col_types = FALSE)
stopifnot(all(c("conf.low", "conf.high") %in% colnames(lmm_05_full)))

motu_lmm_05 <- lmm_05_full %>%
  filter(contrast %in% names(contrast_list), species %in% target_mapping$original_col) %>%
  select(original_col = species, contrast, estimate, lower.CL = conf.low, upper.CL = conf.high, p.value) %>%
  pivot_wider(names_from = contrast, values_from = c(estimate, lower.CL, upper.CL, p.value)) %>%
  left_join(
    lmm_05_wide %>% select(original_col = species, FDR_SSAvsONI = q.value_SSAvsONI, FDR_SSAvsInd = q.value_SSAvsInd),
    by = "original_col"
  )

# mOTUs never detected (> DETECTION_THRESHOLD)
motu_detected <- colSums(target_abund > DETECTION_THRESHOLD) > 0

# Same species screening as 05 (prevalence >= 10% and mean >= 0.01% in any group)
motu_passes_05 <- Reduce(`|`, lapply(levels(model_metadata$Analysis_Group), function(g) {
  idx <- model_metadata$Analysis_Group == g
  colMeans(target_abund[idx, , drop = FALSE] > 0) >= 0.1 &
    colMeans(target_abund[idx, , drop = FALSE]) >= 1E-4
}))
stopifnot(setequal(colnames(target_abund)[motu_passes_05], motu_lmm_05$original_col))

plan(multicore)
options(future.globals.maxSize = 8 * 1024^3)

motu_stats <- target_mapping %>%
  transmute(
    original_col, mOTU_ID = id,
    GTDB_Genus = str_remove(genus, "^g__"),
    GTDB_Species = str_remove(species, "^s__"),
    Detected_in_Any_Sample = motu_detected,
    Passes_05_Screening = motu_passes_05,
    Overall_Prevalence = colMeans(target_abund > DETECTION_THRESHOLD),
    Prevalence_SSA = colMeans(target_abund[model_metadata$Analysis_Group == "Sub-Saharan Africa", , drop = FALSE] > DETECTION_THRESHOLD),
    Prevalence_ONI = colMeans(target_abund[model_metadata$Analysis_Group == "Other Non-Industrialized", , drop = FALSE] > DETECTION_THRESHOLD),
    Prevalence_Ind = colMeans(target_abund[model_metadata$Analysis_Group == "Industrialized", , drop = FALSE] > DETECTION_THRESHOLD),
    Max_Group_Prevalence = pmax(Prevalence_SSA, Prevalence_ONI, Prevalence_Ind),
    Mean_Relative_Abundance = colMeans(target_abund),
    Mean_Relative_Abundance_SSA = colMeans(target_abund[model_metadata$Analysis_Group == "Sub-Saharan Africa", , drop = FALSE]),
    Share_of_Order_Abundance = colSums(target_abund) / sum(target_abund)
  ) %>%
  left_join(motu_lmm_05, by = "original_col") %>%
  mutate(
    # Conservative estimate: the smaller of the two SSA contrasts (as in 08)
    Conservative_Estimate = if_else(
      sign(estimate_SSAvsInd) == sign(estimate_SSAvsONI),
      if_else(abs(estimate_SSAvsInd) < abs(estimate_SSAvsONI), estimate_SSAvsInd, estimate_SSAvsONI),
      0
    )
  ) %>%
  arrange(desc(Conservative_Estimate))

print(
  motu_stats %>%
    filter(Detected_in_Any_Sample) %>%
    group_by(Passes_05_Screening) %>%
    summarise(
      mOTUs = n(),
      Positive_Both = sum(estimate_SSAvsInd > 0 & estimate_SSAvsONI > 0, na.rm = TRUE),
      Positive_Both_P0.05 = sum(estimate_SSAvsInd > 0 & estimate_SSAvsONI > 0 &
                                  p.value_SSAvsInd < 0.05 & p.value_SSAvsONI < 0.05, na.rm = TRUE),
      Negative_Both_P0.05 = sum(estimate_SSAvsInd < 0 & estimate_SSAvsONI < 0 &
                                  p.value_SSAvsInd < 0.05 & p.value_SSAvsONI < 0.05, na.rm = TRUE),
      Share_of_Order_Abundance = sum(Share_of_Order_Abundance),
      .groups = "drop"
    )
)

write_csv(
  motu_stats %>% select(-original_col),
  "results/tables/Supplementary_Table_Robustness_Species_LMM.csv"
)

# --- 4.2 Exclusion scenarios ---
top_enriched <- motu_stats %>% filter(!is.na(Conservative_Estimate)) %>%
  arrange(desc(Conservative_Estimate)) %>% pull(original_col)
top_abundant <- motu_stats %>% arrange(desc(Mean_Relative_Abundance)) %>% pull(original_col)

exclusion_sets <- c(
  list("None (all mOTUs)" = character(0)),
  setNames(map(TOP_K_ENRICHED, ~ head(top_enriched, .x)),
           paste0("Top ", TOP_K_ENRICHED, " most enriched mOTU", if_else(TOP_K_ENRICHED > 1, "s", ""))),
  setNames(map(TOP_K_ABUNDANT, ~ head(top_abundant, .x)),
           paste0("Top ", TOP_K_ABUNDANT, " most abundant mOTU", if_else(TOP_K_ABUNDANT > 1, "s", ""))),
  setNames(map(RARE_PREVALENCE, ~ motu_stats$original_col[motu_stats$Max_Group_Prevalence < .x]),
           paste0("Rare mOTUs (prevalence < ", RARE_PREVALENCE * 100, "% in every group)"))
)

cat("Fitting exclusion scenarios...\n")

exclusion_res <- future_imap_dfr(
  exclusion_sets,
  function(excl, scenario) {
    keep <- setdiff(colnames(target_abund), excl)
    y <- rowSums(target_abund[, keep, drop = FALSE])
    fit_lmm(y, model_metadata) %>%
      mutate(
        Scenario = scenario,
        Excluded_mOTUs = length(excl),
        Remaining_mOTUs = length(keep),
        Share_of_Order_Abundance_Retained = sum(y) / sum(order_abundance),
        Excluded_mOTU_IDs = paste(target_mapping$id[match(excl, target_mapping$original_col)], collapse = "; ")
      )
  },
  .options = furrr_options(seed = TRUE)
) %>%
  mutate(Scenario = factor(Scenario, levels = names(exclusion_sets))) %>%
  arrange(Scenario, contrast)

write_csv(
  exclusion_res %>% relocate(Scenario, Excluded_mOTUs, Remaining_mOTUs, Share_of_Order_Abundance_Retained),
  "results/tables/Supplementary_Table_Robustness_Species_Exclusion.csv"
)


# ==============================================================================
# 5. Leave-one-study-out / Leave-one-country-out
# ==============================================================================

group_sizes <- table(model_metadata$Analysis_Group)

run_leave_one_out <- function(var) {
  units <- model_metadata %>%
    group_by(Left_Out = .data[[var]]) %>%
    summarise(
      Samples_Removed = n(),
      SSA_Samples_Removed = sum(Analysis_Group == "Sub-Saharan Africa"),
      ONI_Samples_Removed = sum(Analysis_Group == "Other Non-Industrialized"),
      Ind_Samples_Removed = sum(Analysis_Group == "Industrialized"),
      .groups = "drop"
    ) %>%
    mutate(
      # Largest fraction of any Analysis_Group's samples removed with this unit
      Max_Group_Fraction_Removed = pmax(SSA_Samples_Removed / group_sizes[["Sub-Saharan Africa"]],
                                        ONI_Samples_Removed / group_sizes[["Other Non-Industrialized"]],
                                        Ind_Samples_Removed / group_sizes[["Industrialized"]]),
      # Group in which this unit accounts for the largest fraction of samples
      Main_Group = case_when(
        SSA_Samples_Removed / group_sizes[["Sub-Saharan Africa"]] == Max_Group_Fraction_Removed ~ "Sub-Saharan Africa",
        ONI_Samples_Removed / group_sizes[["Other Non-Industrialized"]] == Max_Group_Fraction_Removed ~ "Other Non-Industrialized",
        TRUE ~ "Industrialized"
      ),
      Shown_in_Figure = Max_Group_Fraction_Removed >= MIN_GROUP_FRACTION
    )

  res <- future_map_dfr(
    units$Left_Out,
    function(u) {
      keep <- model_metadata[[var]] != u
      r <- fit_lmm(order_abundance[keep], model_metadata[keep, ])
      if (is.null(r)) tibble(Left_Out = u) else mutate(r, Left_Out = u)
    },
    .options = furrr_options(seed = TRUE),
    .progress = FALSE
  )

  units %>% left_join(res, by = "Left_Out")
}

cat("Leave-one-study-out...\n")
loso_res <- run_leave_one_out("study")

cat("Leave-one-country-out...\n")
loco_res <- run_leave_one_out("country")

plan(sequential)

# Both analyses in one table (Excluded_Unit = Study / Country)
write_csv(
  bind_rows(
    loso_res %>% mutate(Excluded_Unit = "Study") %>% arrange(contrast, desc(Samples_Removed)),
    loco_res %>% mutate(Excluded_Unit = "Country") %>% arrange(contrast, desc(Samples_Removed))
  ) %>%
    rename(Excluded = Left_Out) %>%
    relocate(Excluded_Unit, Excluded),
  "results/tables/Supplementary_Table_Robustness_Leave_One_Out.csv"
)


# ==============================================================================
# 6. Summary table
# ==============================================================================

summarise_runs <- function(df, analysis) {
  df %>%
    filter(!is.na(contrast)) %>%
    group_by(contrast) %>%
    summarise(
      Analysis = analysis,
      Fits = n(),
      Estimate_Min = min(estimate),
      Estimate_Max = max(estimate),
      Lower_CL_Min = min(lower.CL),
      P_Max = max(p.value),
      Fits_P_below_0.05 = sum(p.value < 0.05),
      .groups = "drop"
    )
}

failed_fits <- tibble(
  Analysis = c("Leave-one-study-out", "Leave-one-country-out"),
  Failed = c(sum(is.na(loso_res$contrast)), sum(is.na(loco_res$contrast)))
)
print(failed_fits)

robustness_summary <- bind_rows(
  main_res %>%
    transmute(contrast, Analysis = "Main model", Fits = 1,
              Estimate_Min = estimate, Estimate_Max = estimate,
              Lower_CL_Min = lower.CL, P_Max = p.value,
              Fits_P_below_0.05 = as.integer(p.value < 0.05)),
  summarise_runs(exclusion_res %>% filter(Scenario != "None (all mOTUs)"), "Species exclusion"),
  summarise_runs(loso_res, "Leave-one-study-out"),
  summarise_runs(loco_res, "Leave-one-country-out")
) %>%
  relocate(Analysis) %>%
  as_tibble()

print(robustness_summary, width = Inf)

write_csv(robustness_summary, "results/tables/Supplementary_Table_Robustness_Summary.csv")

cat("Done!\n")
