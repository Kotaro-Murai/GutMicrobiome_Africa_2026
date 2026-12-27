# ==============================================================================
# Script: FigS14_environmental_geography.R
# Author: Kotaro Murai
# Description: Geographic composition of the environmental datasets and detection
#              rates of Gastranaerophilales by World Bank region (Supplementary Figure 14).
#              Biomes and detection threshold as in 16_Fig5b_environment.R.
# Input: data/metalog_environmental_metadata.20251210.tsv.gz
#        data/metalog_environmental_motus3.20251210.tsv.gz
#        data/metalog_ocean_metadata.20251210.tsv.gz
#        data/metalog_ocean_motus3.20251210.tsv.gz
#        data/mOTUs_3.0.0_GTDB_tax.tsv.gz
#        results/tables/Supplementary_Table05_Country_Prevalence.csv (from 09)
# Output: results/figures/Supplementary_Figure14_Environmental_Geography
#         results/tables/Supplementary_Table_Environmental_Geography.csv
# Run after: 09_Fig3a_prevalence_map_metagenome.R
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)
library(data.table)
library(countrycode)
library(patchwork)
library(scales)

source("scripts/00_plot_styles.R")

outdir <- "results/figures/"
tabdir <- "results/tables/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(tabdir, showWarnings = FALSE, recursive = TRUE)

# Global Parameters (same as 16)
TARGET_ORDER <- "Gastranaerophilales"
ABUNDANCE_THRESHOLD <- 0.0001
MIN_SAMPLES_REGION  <- 10   # Minimum samples per region shown in panel b
MIN_SAMPLES_COUNTRY <- 5    # Minimum wastewater samples per country (panel c)

df_tax <- read_tsv("data/mOTUs_3.0.0_GTDB_tax.tsv.gz", show_col_types = FALSE)
if(!"id" %in% colnames(df_tax)) colnames(df_tax)[1] <- "id"


# ==============================================================================
# 1. Data Extraction and Biome Categorization (as in 16)
# ==============================================================================
extract_target_abundance <- function(meta_path, motus_path, dataset_name) {
  cat(sprintf(" -> Processing %s dataset...\n", dataset_name))

  meta <- read_tsv(meta_path, show_col_types = FALSE)
  if(!"environment_material" %in% colnames(meta)) {
    meta <- meta %>% mutate(environment_material = NA_character_)
  }
  meta <- meta %>%
    select(sample_alias, study_code, geographic_location, environment_material) %>%
    mutate(across(everything(), as.character))

  motus <- fread(motus_path) %>% as.data.frame() %>% column_to_rownames("rowname")

  mapping <- data.frame(original_col = colnames(motus)) %>%
    mutate(id = str_extract(original_col, "(?<=\\[)[^\\[\\]]+(?=\\]$)")) %>%
    left_join(df_tax, by = "id")
  target_cols <- mapping %>% filter(str_detect(order, TARGET_ORDER)) %>% pull(original_col)

  abundance_df <- data.frame(
    sample_alias = rownames(motus),
    Abundance_Target = rowSums(motus[, target_cols, drop = FALSE], na.rm = TRUE) / rowSums(motus, na.rm = TRUE),
    Dataset = dataset_name,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      Abundance_Target = replace_na(Abundance_Target, 0),
      Detected_Target = Abundance_Target > ABUNDANCE_THRESHOLD
    )

  res <- meta %>% inner_join(abundance_df, by = "sample_alias")
  rm(motus); gc()
  return(res)
}

cat("\nLoading environmental and oceanic datasets...\n")
df_env   <- extract_target_abundance("data/metalog_environmental_metadata.20251210.tsv.gz",
                                     "data/metalog_environmental_motus3.20251210.tsv.gz", "Environment")
df_ocean <- extract_target_abundance("data/metalog_ocean_metadata.20251210.tsv.gz",
                                     "data/metalog_ocean_motus3.20251210.tsv.gz", "Ocean")

target_biomes <- c("Ocean", "Soil", "Freshwater", "Wastewater", "Air & Dust", "Sediment")

df_analysis <- bind_rows(df_env, df_ocean) %>%
  mutate(mat_clean = tolower(str_remove(environment_material, "\\s*\\[ENVO:.*\\]"))) %>%
  mutate(
    Biome_Group = case_when(
      Dataset == "Ocean" & str_detect(mat_clean, "sediment") ~ "Sediment",
      Dataset == "Ocean" ~ "Ocean",
      str_detect(mat_clean, "soil") ~ "Soil",
      str_detect(mat_clean, "sediment") ~ "Sediment",
      str_detect(mat_clean, "^(coastal )?sea water$") ~ "Ocean",
      str_detect(mat_clean, "fresh water|river|lake|groundwater|pond water") ~ "Freshwater",
      str_detect(mat_clean, "waste|sewage|sludge|biosolids") ~ "Wastewater",
      str_detect(mat_clean, "\\bair\\b|dust|aerosol") ~ "Air & Dust",
      TRUE ~ "Other"
    )
  ) %>%
  filter(Biome_Group %in% target_biomes)


# ==============================================================================
# 2. Country -> World Bank Region
# ==============================================================================
# countrycode "region" = World Bank regions (same labels as the human metadata)
NOT_ASSIGNED <- "Not assigned (open ocean / polar)"

df_analysis <- df_analysis %>%
  mutate(
    iso3 = countrycode(geographic_location, "country.name", "iso3c",
                       custom_match = c("Kosovo" = "XKX"), warn = FALSE),
    Region = countrycode(iso3, "iso3c", "region",
                         custom_match = c("XKX" = "Europe & Central Asia"), warn = FALSE),
    Region = replace_na(Region, NOT_ASSIGNED)
  )

cat("\nLocations not assigned to a country/region:\n")
print(df_analysis %>% filter(Region == NOT_ASSIGNED) %>% count(Biome_Group, geographic_location, sort = TRUE), n = 50)

region_levels <- c("Sub-Saharan Africa", "Middle East & North Africa", "South Asia",
                   "East Asia & Pacific", "Europe & Central Asia",
                   "Latin America & Caribbean", "North America", NOT_ASSIGNED)
region_colors <- c(
  # Sub-Saharan Africa in the main-figure orange (group_colors)
  "Sub-Saharan Africa"         = "#E69F00",
  "Middle East & North Africa" = "#D55E00",
  "South Asia"                 = "#F0E442",
  "East Asia & Pacific"        = "#009E73",
  "Europe & Central Asia"      = "#56B4E9",
  "Latin America & Caribbean"  = "#CC79A7",
  "North America"              = "#0072B2",
  "Not assigned (open ocean / polar)" = "gray75"
)
df_analysis <- df_analysis %>% mutate(Region = factor(Region, levels = region_levels))

# Wilson score 95% CI
wilson_ci <- function(x, n, z = 1.96) {
  p <- x / n
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
  tibble(CI95_Lower = pmax(0, center - half), CI95_Upper = pmin(1, center + half))
}

summarise_detection <- function(df) {
  df %>%
    summarise(
      n_Samples   = n(),
      n_Studies   = n_distinct(study_code),
      n_Countries = n_distinct(iso3, na.rm = TRUE),
      n_Detected  = sum(Detected_Target),
      .groups = "drop"
    ) %>%
    mutate(Prevalence = n_Detected / n_Samples,
           wilson_ci(n_Detected, n_Samples))
}


# ==============================================================================
# 3. Tables
# ==============================================================================
cat("\nBuilding supplementary tables...\n")

# 3a. Biome x Region
tab_region <- df_analysis %>%
  group_by(Biome_Group, Region) %>%
  summarise_detection() %>%
  group_by(Biome_Group) %>%
  mutate(Fraction_of_Biome_Samples = n_Samples / sum(n_Samples)) %>%
  ungroup() %>%
  mutate(Biome_Group = factor(Biome_Group, levels = target_biomes)) %>%
  arrange(Biome_Group, Region)

# 3b. Biome x Country
tab_country <- df_analysis %>%
  filter(!is.na(iso3)) %>%
  group_by(Biome_Group, Region, Country = geographic_location, iso3) %>%
  summarise_detection() %>%
  mutate(Biome_Group = factor(Biome_Group, levels = target_biomes)) %>%
  arrange(Biome_Group, desc(n_Samples))

# 3c. Wastewater by original environment material (console only)
tab_ww_material <- df_analysis %>%
  filter(Biome_Group == "Wastewater") %>%
  group_by(Environment_Material = mat_clean) %>%
  summarise_detection() %>%
  arrange(desc(n_Samples))

print(tab_region %>% filter(Biome_Group %in% c("Wastewater", "Soil")), n = Inf)
print(tab_ww_material)


# ==============================================================================
# 4. Panel a: Geographic composition of each biome
# ==============================================================================
biome_n <- df_analysis %>% count(Biome_Group) %>%
  mutate(Biome_Label = paste0(Biome_Group, " (n=", comma(n), ")"))

comp_df <- tab_region %>%
  left_join(biome_n %>% select(Biome_Group, Biome_Label), by = "Biome_Group") %>%
  mutate(Biome_Label = factor(Biome_Label, levels = rev(biome_n$Biome_Label[match(target_biomes, biome_n$Biome_Group)])))

p_comp <- ggplot(comp_df, aes(x = Fraction_of_Biome_Samples * 100, y = Biome_Label, fill = Region)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.1) +
  scale_fill_manual(values = region_colors, drop = FALSE, name = NULL) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Samples (%)", y = NULL) +
  theme_nature(base_size = 6) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "right")


# ==============================================================================
# 5. Panel b: Detection rate by region (Wastewater and Soil)
# ==============================================================================
prev_df <- tab_region %>%
  filter(Biome_Group %in% c("Wastewater", "Soil"),
         Region != NOT_ASSIGNED,
         n_Samples >= MIN_SAMPLES_REGION) %>%
  mutate(Biome_Group = factor(Biome_Group, levels = c("Wastewater", "Soil")),
         Region = factor(Region, levels = rev(region_levels)))

p_prev <- ggplot(prev_df, aes(x = Prevalence * 100, y = Region, color = Region)) +
  geom_errorbarh(aes(xmin = CI95_Lower * 100, xmax = CI95_Upper * 100), height = 0.25, linewidth = 0.3) +
  geom_point(size = 1.2) +
  geom_text(aes(x = 103, label = paste0("n=", comma(n_Samples))), hjust = 0, size = 6 / .pt, color = "black") +
  facet_wrap(~ Biome_Group, nrow = 1) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_x_continuous(breaks = seq(0, 100, 50), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 100), clip = "off") +
  labs(x = "Detection rate (%)", y = NULL) +
  theme_nature(base_size = 6) +
  supp_strip_theme +
  theme(panel.spacing.x = unit(9, "mm"),
        plot.margin = margin(5.5, 9 * 2.845, 5.5, 5.5))


# ==============================================================================
# 6. Panel c: Wastewater detection vs human gut prevalence (country level)
# ==============================================================================
# Human gut prevalence per country (>= 10 samples) from 09_Fig3a_prevalence_map_metagenome.R
human_prev_file <- "results/tables/Supplementary_Table05_Country_Prevalence.csv"
if (!file.exists(human_prev_file)) stop(human_prev_file, " not found. Run 09_Fig3a_prevalence_map_metagenome.R first.")
human_prev <- read_csv(human_prev_file, show_col_types = FALSE) %>%
  mutate(iso3 = countrycode(Country, "country.name", "iso3c", warn = FALSE),
         Human_Prevalence = Positive_Samples / Total_Samples) %>%
  select(iso3, Human_Prevalence)

ww_human <- tab_country %>%
  filter(Biome_Group == "Wastewater", n_Samples >= MIN_SAMPLES_COUNTRY) %>%
  inner_join(human_prev, by = "iso3")

ct <- cor.test(ww_human$Prevalence, ww_human$Human_Prevalence, method = "spearman", exact = FALSE)
cat(sprintf("\nWastewater vs human gut prevalence: Spearman rho = %.2f, P = %.3g (n = %d countries)\n",
            ct$estimate, ct$p.value, nrow(ww_human)))

p_corr <- ggplot(ww_human, aes(x = Human_Prevalence * 100, y = Prevalence * 100)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "gray40", linewidth = 0.35) +
  geom_point(aes(color = Region, size = n_Samples), alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = Country), size = 6 / .pt, segment.size = 0.15,
                           min.segment.length = 0, max.overlaps = Inf,
                           box.padding = 0.3, force = 10, force_pull = 0.1,
                           max.iter = 1e5, max.time = 5, seed = 1) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_size_area(max_size = 3, name = "Wastewater\nsamples") +
  annotate("text", x = 0, y = 100, hjust = 0, vjust = 1, size = 6 / .pt,
           label = sprintf("Spearman's rho = %.2f\nP = %.3f", ct$estimate, ct$p.value)) +
  # room below 0 for the labels of the countries near 0
  coord_cartesian(xlim = c(0, 100), ylim = c(-12, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  labs(x = "Human gut prevalence (%)", y = "Wastewater detection rate (%)") +
  theme_nature(base_size = 6) +
  theme(aspect.ratio = 1)


# ==============================================================================
# 7. Export Table (Region- and Country-Level Detection)
# ==============================================================================
supp_table <- bind_rows(
  tab_region %>%
    mutate(Level = "Region"),
  tab_country %>%
    ungroup() %>%
    left_join(human_prev, by = "iso3") %>%
    mutate(Level = "Country",
           In_Panel_c = Biome_Group == "Wastewater" & iso3 %in% ww_human$iso3)
) %>%
  select(Level, Biome = Biome_Group, Region, Country, ISO3 = iso3,
         n_Samples, n_Studies, n_Countries, n_Detected,
         Detection_Rate = Prevalence, CI95_Lower, CI95_Upper,
         Fraction_of_Biome_Samples, Human_Gut_Prevalence = Human_Prevalence,
         In_Panel_c) %>%
  mutate(Level = factor(Level, levels = c("Region", "Country")),
         Biome = factor(Biome, levels = target_biomes)) %>%
  arrange(Level, Biome, Region, desc(n_Samples))

write_csv(supp_table, paste0(tabdir, "Supplementary_Table_Environmental_Geography.csv"))


# ==============================================================================
# 8. Combine and Export Figure
# ==============================================================================
p_final <- p_comp / (p_prev | p_corr) +
  plot_layout(heights = c(0.75, 1.5)) +
  plot_annotation(tag_levels = "a") &
  supp_tag_theme

outfile <- paste0(outdir, "Supplementary_Figure14_Environmental_Geography")
save_supp_figure(p_final, outfile, width = 180, height = 135)

cat("\nAnalysis complete. Outputs saved to results/ directories.\n")
