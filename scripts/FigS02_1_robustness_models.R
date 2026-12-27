# ==============================================================================
# Script: FigS02_1_robustness_models.R
# Author: Kotaro Murai
# Description: Robustness of the Gastranaerophilales enrichment (same model as
#              05_Fig2a_species_lmm.R and 08_Fig2d_higher_rank_lmm.R). Population groups are
#              kept fixed.
#              1. Order-level model with all samples.
#              2. Species-level (mOTU) results for Gastranaerophilales, taken from 05.
#              3. Order-level model leaving out one study or one country at a time.
#              The figure is drawn by FigS02_2_robustness_figure.R.
# Input: data/metalog_motus3_processed.tsv.gz, data/mOTUs_3.0.0_GTDB_tax.tsv.gz,
#        data/metadata_with_groups_processed.tsv.gz
#        results/tables/lmm_results_species_full.csv, lmm_results_species_wide.csv
# Output: results/tables/lmm_robustness_species.csv, lmm_robustness_leave_one_out.csv
# Run after: 05_Fig2a_species_lmm.R
# ==============================================================================

library(tidyverse)
library(lmerTest)
library(emmeans)
library(future)
library(furrr)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

TARGET_TAXON <- "o__Gastranaerophilales"
PSEUDO_COUNT <- 1E-4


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

order_abundance <- rowSums(species_data[, target_mapping$original_col])
rm(species_data); gc()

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

# Fit the main LMM and return SSA contrasts (estimate, 95% CI, p).
fit_lmm <- function(y, dat) {
  dat$log10_abundance <- log10(y + PSEUDO_COUNT)
  dat <- droplevels(dat)

  tryCatch({
    suppressMessages({
      model <- lmer(log10_abundance ~ Analysis_Group + disease_group + (1 | study) + (1 | country),
                    data = dat)
      emm <- emmeans(model, ~ Analysis_Group, lmer.df = "satterthwaite")
      as.data.frame(summary(contrast(emm, method = contrast_list), infer = TRUE)) %>%
        rename(any_of(c(lower.CL = "asymp.LCL", upper.CL = "asymp.UCL"))) %>%
        transmute(contrast, estimate, lower.CL, upper.CL, p.value)
    })
  }, error = function(e) {
    message("Model failed: ", conditionMessage(e))
    NULL
  })
}


# ==============================================================================
# 3. Model with all samples
# ==============================================================================

cat("Fitting main model...\n")

main_res <- fit_lmm(order_abundance, model_metadata)
print(main_res)


# ==============================================================================
# 4. Species-level (mOTU) results
# ==============================================================================
# From 05_Fig2a_species_lmm.R (same model; FDR = BH over all screened species, as in
# Supplementary Table 3). Only mOTUs passing the screening of 05 have results.
cat("Loading species-level LMM results from 05...\n")

lmm_05_full <- read_csv("results/tables/lmm_results_species_full.csv", show_col_types = FALSE)
lmm_05_wide <- read_csv("results/tables/lmm_results_species_wide.csv", show_col_types = FALSE)

motu_res <- lmm_05_full %>%
  filter(contrast %in% names(contrast_list), species %in% target_mapping$original_col) %>%
  select(original_col = species, contrast, estimate, lower.CL = conf.low, upper.CL = conf.high, p.value) %>%
  pivot_wider(names_from = contrast, values_from = c(estimate, lower.CL, upper.CL, p.value)) %>%
  left_join(
    lmm_05_wide %>% select(original_col = species, FDR_SSAvsONI = q.value_SSAvsONI, FDR_SSAvsInd = q.value_SSAvsInd),
    by = "original_col"
  ) %>%
  left_join(target_mapping %>% transmute(original_col, mOTU_ID = id, GTDB_Species = str_remove(species, "^s__")),
            by = "original_col") %>%
  mutate(
    # Conservative estimate: the smaller of the two SSA contrasts (as in 07)
    Conservative_Estimate = if_else(
      sign(estimate_SSAvsInd) == sign(estimate_SSAvsONI),
      if_else(abs(estimate_SSAvsInd) < abs(estimate_SSAvsONI), estimate_SSAvsInd, estimate_SSAvsONI),
      0
    )
  ) %>%
  select(-original_col) %>%
  arrange(desc(Conservative_Estimate))

write_csv(motu_res, "results/tables/lmm_robustness_species.csv")


# ==============================================================================
# 5. Leave-one-study-out / Leave-one-country-out
# ==============================================================================

plan(multicore)
options(future.globals.maxSize = 8 * 1024^3)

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
      )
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

loo_res <- bind_rows(
  main_res %>% mutate(Excluded_Unit = "None"),
  loso_res %>% mutate(Excluded_Unit = "Study"),
  loco_res %>% mutate(Excluded_Unit = "Country")
) %>%
  rename(Excluded = Left_Out) %>%
  relocate(Excluded_Unit, Excluded)

write_csv(loo_res, "results/tables/lmm_robustness_leave_one_out.csv")

# Range over all fits (failed fits would appear with contrast = NA)
loo_res %>%
  group_by(Excluded_Unit, contrast) %>%
  summarise(Fits = n(), Estimate_Min = min(estimate), Estimate_Max = max(estimate),
            P_Max = max(p.value), .groups = "drop") %>%
  print(width = Inf)

cat("Done!\n")
