# ==============================================================================
# Script: FigS12_expanded_genomes_ani.R
# Author: Kotaro Murai
# Description: Within-species ANI of Gastranaerophilales genomes from UHGG v2, AWI-Gen 2
#              (Maghini_2025) and Carter_2023 (3,245 genomes) (Supplementary Figure 12).
#              Added MAGs were assigned to the 62 UHGG species clusters with skani
#              (ANI >= 95%, alignment fraction >= 30%); 215 MAGs match no UHGG species.
#              Heatmaps show the 10 species with the most genomes (CheckM completeness
#              >= 80%, contamination < 5%), ordered by average-linkage clustering of
#              100 - ANI (dendrogram above each heatmap; scale bar = 1% ANI).
# Input: data/expanded_gastranaerophilales_genomes.tsv.gz
#        data/expanded_gastranaerophilales_species_catalogue.tsv
#        data/expanded_gastranaerophilales_top10_ani_members.tsv
#        data/expanded_gastranaerophilales_top10_ani_pairs.tsv.gz
#        data/vampirovibrionia_representatives.tsv (species names)
# Output: results/figures/Supplementary_Figure12_Expanded_Gastranaerophilales
#         results/tables/Supplementary_Table19_Expanded_Genomes.csv
#         results/tables/Supplementary_Table_Expanded_Species_Clusters.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # for >= and <= in labels

source("scripts/00_plot_styles.R")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 0. Inputs and settings
# ==============================================================================

file_genomes      <- "data/expanded_gastranaerophilales_genomes.tsv.gz"
file_catalogue    <- "data/expanded_gastranaerophilales_species_catalogue.tsv"
file_ani_members  <- "data/expanded_gastranaerophilales_top10_ani_members.tsv"
file_ani_pairs    <- "data/expanded_gastranaerophilales_top10_ani_pairs.tsv.gz"

BASE_SIZE <- 6
ANI_FLOOR <- 95                      # colour scale 95-100%; lower values in the lowest colour
DENDRO_FRAC <- 0.25                  # dendrogram band height as a fraction of the heatmap side

# --- Origin / study encoding ---
# All African genomes are from sub-Saharan countries (Tanzania, South Africa,
# Kenya, Burkina Faso, Ghana, Madagascar): SSA colour of the other figures
ORIGIN_COLORS <- c("Africa" = unname(group_colors["Sub-Saharan Africa"]), "Non-Africa" = "#9E9E9E")
ORIGIN_LABELS <- c("Africa" = "Sub-Saharan Africa", "Non-Africa" = "Non-Africa")
# AWI-Gen 2 = Maghini_2025
STUDY_COLORS  <- c("UHGG v2" = "#333333", "Maghini_2025" = "#B07AA1", "Carter_2023" = "#9C755F")
HEAT_COLOURS  <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")

add_origin_study <- function(meta) {
  meta %>%
    mutate(
      Origin = factor(Origin_Africa, levels = names(ORIGIN_COLORS)),
      Study = factor(recode(Dataset, UHGG = "UHGG v2", awi_gen2 = "Maghini_2025", hadza = "Carter_2023"),
                     levels = names(STUDY_COLORS)))
}

# --- Species display names ---
# Cluster taxonomy is GTDB r202 (UHGG v2); names are mapped to the later GTDB
# release used in the manuscript.
#   1. r202 species whose epithet (e.g. sp001765415) is a GTDB species
#      representative of the manuscript take that species name.
#   2. Other species keep the r202 epithet with the manuscript genus where the
#      r202 genus maps to a single manuscript genus (Zag1 -> Stercorousia, etc.).
#   3. Clusters without a species: "<genus> sp. [ID]"; without a genus in r202:
#      "Unclassified [ID]".
species_display_names <- function(catalogue_file = file_catalogue,
                                  rep_file = "data/vampirovibrionia_representatives.tsv") {
  cat_sp <- readr::read_tsv(catalogue_file, show_col_types = FALSE) %>%
    dplyr::transmute(Cluster, Cluster_source,
                     Family_r202 = stringr::str_match(Taxonomy, "f__([^;]*)")[, 2],
                     Genus_r202 = stringr::str_match(Taxonomy, "g__([^;]*)")[, 2],
                     Species_r202 = stringr::str_match(Taxonomy, "s__([^;]*)")[, 2],
                     Epithet = stringr::str_extract(Species_r202, "sp[0-9]{9}(_[A-Z]+)?"))
  reps <- readr::read_tsv(rep_file, show_col_types = FALSE) %>%
    dplyr::transmute(Genus_ms = Genus, Species_ms = Species, Epithet = stringr::str_extract(Species, "sp[0-9]{9}(_[A-Z]+)?")) %>%
    dplyr::filter(!is.na(Epithet)) %>% dplyr::distinct()
  stopifnot(!anyDuplicated(reps$Epithet))

  x <- dplyr::left_join(cat_sp, reps, by = "Epithet")
  genus_map <- x %>% dplyr::filter(!is.na(Genus_ms)) %>% dplyr::distinct(Genus_r202, Genus_ms) %>%
    dplyr::group_by(Genus_r202) %>% dplyr::filter(dplyr::n() == 1) %>% dplyr::ungroup()

  x %>%
    dplyr::left_join(dplyr::rename(genus_map, Genus_mapped = Genus_ms), by = "Genus_r202") %>%
    dplyr::mutate(
      Genus_show = dplyr::coalesce(Genus_mapped, dplyr::na_if(Genus_r202, "")),
      Display_name = dplyr::case_when(
        !is.na(Species_ms) ~ Species_ms,
        !is.na(Epithet) ~ paste(Genus_show, Epithet),
        !is.na(Genus_show) ~ paste0(Genus_show, " sp. [", Cluster, "]"),
        TRUE ~ paste0("Unclassified [", Cluster, "]")),
      Name_basis = dplyr::case_when(
        !is.na(Species_ms) ~ "GTDB species (manuscript)",
        !is.na(Epithet) & !is.na(Genus_mapped) & Genus_mapped != Genus_r202 ~ "r202 epithet, manuscript genus",
        !is.na(Epithet) ~ "r202 species",
        !is.na(Genus_mapped) & Genus_mapped != Genus_r202 ~ "genus only, manuscript genus",
        !is.na(Genus_show) ~ "genus only (r202)",
        TRUE ~ "no genus in GTDB r202")) %>%
    # two UHGG clusters share one GTDB species (CAG-484 sp000431315): add the cluster ID
    dplyr::group_by(Display_name) %>%
    dplyr::mutate(Display_name = if (dplyr::n() > 1) paste0(Display_name, " [", Cluster, "]") else Display_name) %>%
    dplyr::ungroup() %>%
    dplyr::select(Cluster, Cluster_source, Display_name, Name_basis, Species_r202, Genus_r202)
}

# ==============================================================================
# 1. Load data
# ==============================================================================

meta <- read_tsv(file_genomes, show_col_types = FALSE) %>%
  rename(Study_accession = Study) %>%          # Study is redefined as UHGG v2 / Maghini_2025 / Carter_2023
  add_origin_study() %>%
  mutate(Assigned = Cluster_source == "UHGG")  # Cluster_source "Additional" = no UHGG species (ANI >= 95%, AF >= 30%)
stopifnot(nrow(meta) == 3245, sum(meta$Assigned) == 3030, !anyNA(meta$Origin), !anyNA(meta$Study))
assigned <- filter(meta, Assigned)

sp_names <- species_display_names() %>% filter(Cluster_source == "UHGG")
stopifnot(nrow(sp_names) == 62)

members <- read_tsv(file_ani_members, show_col_types = FALSE) %>%
  left_join(meta %>% select(Genome, Cluster_meta = Cluster, Origin, Study), by = "Genome")
stopifnot(!anyNA(members$Origin), all(members$Cluster == members$Cluster_meta), !anyDuplicated(members$Genome))
pairs <- read_tsv(file_ani_pairs, show_col_types = FALSE)

# species in the figure, ordered by the number of genomes (= MAGs in the set)
TOP10 <- members %>% count(Cluster, name = "Genomes") %>%
  arrange(desc(Genomes), Cluster)
stopifnot(nrow(TOP10) == 10, all(TOP10$Cluster %in% sp_names$Cluster))
# the 10 species are the 10 with the most genomes (all 3,245 genomes, any quality)
stopifnot(setequal(TOP10$Cluster, count(meta, Cluster) %>% slice_max(n, n = 10, with_ties = FALSE) %>% pull(Cluster)))
short_name <- function(cid) str_remove(sp_names$Display_name[match(cid, sp_names$Cluster)], " \\[.*\\]$")

# ==============================================================================
# 2. Within-Species ANI Heatmaps of the Top 10 Species
# ==============================================================================

# heatmap body drawn as an up-sampled raster (each genome = several pixels, no
# interpolation) so it stays sharp in PDF viewers; annotation strips are vector tiles
heat_pal <- scales::gradient_n_pal(HEAT_COLOURS)

ani_matrix <- function(cid) {
  g <- members$Genome[members$Cluster == cid]
  p <- filter(pairs, Cluster == cid)
  stopifnot(nrow(p) == choose(length(g), 2), all(c(p$Genome_1, p$Genome_2) %in% g))
  M <- matrix(NA_real_, length(g), length(g), dimnames = list(g, g))
  M[cbind(p$Genome_1, p$Genome_2)] <- p$ANI
  M[cbind(p$Genome_2, p$Genome_1)] <- p$ANI
  diag(M) <- 100
  stopifnot(!anyNA(M))
  M
}

heatmap_plot <- function(cid, pixels = 1200) {
  M <- ani_matrix(cid); n <- nrow(M)
  hc <- hclust(as.dist(100 - M), method = "average")
  o <- hc$order
  M <- M[o, o]
  mo <- members[match(rownames(M), members$Genome), ]
  z <- (pmin(pmax(M, ANI_FLOOR), 100) - ANI_FLOOR) / (100 - ANI_FLOOR)
  cm <- matrix(heat_pal(z), n, n)
  k <- max(1, ceiling(pixels / n)); idx <- rep(seq_len(n), each = k)
  img <- as.raster(cm[idx, idx])                 # row 1 (first genome) drawn at the top
  lim <- c(0.5, n + 0.5)
  # Origin and Study strips and the dendrogram above the body, in the same plot
  # so that the square body, strips and dendrogram stay together (coord_fixed)
  h <- 0.045 * n; gap <- 0.01 * n
  strips <- bind_rows(
    tibble(x = seq_len(n), ymin = n + 0.5 + gap + h, fill = unname(ORIGIN_COLORS[as.character(mo$Origin)])),
    tibble(x = seq_len(n), ymin = n + 0.5 + gap, fill = unname(STUDY_COLORS[as.character(mo$Study)])))
  stopifnot(!anyNA(strips$fill))
  # dendrogram: leaves at x = 1..n (same order as the body), height 100 - ANI
  # scaled so that the root is at DENDRO_FRAC of the heatmap side (scale bar 1%)
  h_max <- max(hc$height)
  y0 <- n + 0.5 + 2 * gap + 2 * h; k_y <- DENDRO_FRAC * n / h_max
  seg <- dendextend::as.ggdend(as.dendrogram(hc))$segments
  stopifnot(identical(labels(as.dendrogram(hc)), rownames(M)))
  seg <- mutate(seg, y = y0 + y * k_y, yend = y0 + yend * k_y)
  scale_bar <- tibble(x = 0.5 - 0.03 * n, y = y0, yend = y0 + 1 * k_y)   # 1% ANI
  y_top <- y0 + h_max * k_y
  p <- ggplot() +
    annotation_raster(img, xmin = lim[1], xmax = lim[2], ymin = lim[1], ymax = lim[2], interpolate = FALSE) +
    geom_rect(data = strips, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymin + h, fill = fill),
              colour = NA) +
    geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.15, lineend = "square") +
    geom_segment(data = scale_bar, aes(x = x, y = y, xend = x, yend = yend), linewidth = 0.25) +
    geom_text(data = scale_bar, aes(x = x, y = (y + yend) / 2, label = "1%"), hjust = 1.25,
              size = BASE_SIZE / .pt) +
    scale_fill_identity() +
    coord_fixed(xlim = lim, ylim = c(lim[1], y_top), expand = FALSE, clip = "off") +
    labs(title = short_name(cid), subtitle = sprintf("n = %d", n)) +
    theme_void(base_size = BASE_SIZE) +
    theme(plot.title = element_text(face = "bold", size = BASE_SIZE),
          plot.subtitle = element_text(size = BASE_SIZE, margin = margin(b = 1.5)),
          plot.margin = margin(2, 3, 2, 12))
  p
}

b_list <- map(TOP10$Cluster, heatmap_plot)

# shared legend (same scales as the heatmaps): one legend box with Origin, Source
# and ANI side by side, top-aligned, in the bottom row
# (invisible tiles; ggnewscale gives the three fill scales)
dummy <- tibble(x = 1:3, ANI = c(95, 97.5, 100),
                O = factor(c("Africa", "Non-Africa", "Non-Africa"), levels = names(ORIGIN_COLORS)),
                S = factor(names(STUDY_COLORS), levels = names(STUDY_COLORS)))
legend_cell <- ggplot(dummy, aes(x, 1)) +
  geom_tile(aes(fill = O), alpha = 0) +
  scale_fill_manual(values = ORIGIN_COLORS, labels = ORIGIN_LABELS, name = "Origin",
                    guide = guide_legend(order = 1, override.aes = list(alpha = 1))) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(fill = S), alpha = 0) +
  scale_fill_manual(values = STUDY_COLORS, name = "Source",
                    guide = guide_legend(order = 2, override.aes = list(alpha = 1))) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(fill = ANI), alpha = 0) +
  scale_fill_gradientn(colours = HEAT_COLOURS, limits = c(ANI_FLOOR, 100), breaks = seq(95, 100, 1),
                       labels = c("\u226495", 96:100), name = "ANI (%)",
                       guide = guide_colourbar(order = 3, barheight = unit(10, "mm"), barwidth = unit(2.5, "mm"))) +
  theme_void(base_size = BASE_SIZE) +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.75), legend.justification = c(0.5, 1),
        legend.box = "horizontal", legend.box.just = "top", legend.spacing.x = unit(4, "mm"),
        legend.title = element_text(size = BASE_SIZE, face = "bold"), legend.text = element_text(size = BASE_SIZE),
        legend.key.size = unit(2.5, "mm"))

# ==============================================================================
# 3. Combine
# ==============================================================================

# 4 columns; the legend fills the last two cells
fig <- wrap_plots(c(b_list, list(legend_cell)),
                  design = "ABCD\nEFGH\nIJKK")

# ==============================================================================
# 4. Supplementary Table 19 and Species Cluster Table
# ==============================================================================

# SSA = sub-Saharan Africa. The UHGG species cluster is named by its representative genome (MGYG...).
supp_table_19 <- meta %>%
  left_join(sp_names %>% select(Cluster, Species = Display_name), by = "Cluster") %>%
  transmute(
    Genome, Original_ID, Study = as.character(Study),
    Origin = unname(ORIGIN_LABELS[as.character(Origin)]),
    Country = recode(Country, "United Republic of Tanzania" = "Tanzania"),
    Site, Population, Study_Accession = Study_accession, Sample_ID, BioSample, Genome_Type = Genome_type,
    Completeness, Contamination, Length = Genome_length, N50, N_contigs, Quality_Tier = Quality_tier,
    UHGG_Species_Cluster = if_else(Assigned, Cluster, "Unassigned"),
    Species = if_else(Assigned, Species, NA_character_),
    In_ANI_Heatmap = Genome %in% members$Genome
  ) %>%
  arrange(UHGG_Species_Cluster == "Unassigned", UHGG_Species_Cluster, Study, Genome)
stopifnot(nrow(supp_table_19) == 3245, !anyDuplicated(supp_table_19$Genome), !anyNA(supp_table_19$Origin),
          sum(supp_table_19$UHGG_Species_Cluster == "Unassigned") == 215, sum(supp_table_19$In_ANI_Heatmap) == nrow(members),
          !anyNA(supp_table_19$Species[supp_table_19$UHGG_Species_Cluster != "Unassigned"]))
write_csv(supp_table_19, "results/tables/Supplementary_Table19_Expanded_Genomes.csv")

genome_counts <- assigned %>%
  mutate(Column = paste0("N_Genomes_", recode(as.character(Study), "UHGG v2" = "UHGG", "Maghini_2025" = "AWIGen2",
                                              "Carter_2023" = "Carter"),
                         "_", recode(as.character(Origin), "Africa" = "SSA", "Non-Africa" = "NonAfrica"))) %>%
  count(Cluster, Column) %>%
  pivot_wider(names_from = Column, values_from = n, values_fill = 0)

species_clusters <- read_tsv(file_catalogue, show_col_types = FALSE) %>%
  filter(Cluster %in% sp_names$Cluster) %>%
  { stopifnot(all(.$Cluster == .$Representative)); . } %>%
  select(Cluster, GTDB_r202_Taxonomy = Taxonomy) %>%
  left_join(sp_names %>% select(Cluster, Species = Display_name, Name_Basis = Name_basis), by = "Cluster") %>%
  left_join(genome_counts, by = "Cluster") %>%
  left_join(TOP10 %>% rename(N_Genomes_ANI_Heatmap = Genomes), by = "Cluster") %>%
  mutate(across(starts_with("N_Genomes_"), ~ replace_na(.x, 0L)),
         N_Genomes_SSA = rowSums(across(ends_with("_SSA"))),
         N_Genomes_NonAfrica = rowSums(across(ends_with("_NonAfrica"))),
         N_Genomes_Total = N_Genomes_SSA + N_Genomes_NonAfrica,
         In_ANI_Heatmap = Cluster %in% TOP10$Cluster) %>%
  select(UHGG_Species_Cluster = Cluster, Species, Name_Basis, GTDB_r202_Taxonomy,
         any_of(c("N_Genomes_UHGG_SSA", "N_Genomes_UHGG_NonAfrica", "N_Genomes_AWIGen2_SSA",
                  "N_Genomes_AWIGen2_NonAfrica", "N_Genomes_Carter_SSA", "N_Genomes_Carter_NonAfrica")),
         N_Genomes_SSA, N_Genomes_NonAfrica, N_Genomes_Total, In_ANI_Heatmap, N_Genomes_ANI_Heatmap) %>%
  arrange(desc(N_Genomes_Total))
stopifnot(nrow(species_clusters) == 62, sum(species_clusters$N_Genomes_Total) == 3030,
          all(species_clusters$N_Genomes_Total > 0),
          setequal(species_clusters$UHGG_Species_Cluster, setdiff(supp_table_19$UHGG_Species_Cluster, "Unassigned")))
write_csv(species_clusters, "results/tables/Supplementary_Table_Expanded_Species_Clusters.csv")

# ==============================================================================
# 5. Save Figure
# ==============================================================================

outfile <- "results/figures/Supplementary_Figure12_Expanded_Gastranaerophilales"
save_supp_figure(fig, outfile, width = 180, height = 180)
message("Finished: ", outfile)
