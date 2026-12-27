# ==============================================================================
# Script: FigS08_flagellar_heatmap.R
# Author: Kotaro Murai
# Description: Presence/absence of the KEGG flagellar assembly KOs (map02040) in the
#              UHGG Gastranaerophilales species representatives (Supplementary Figure 8).
# Input: data/genomes-all_metadata.tsv.gz, data/genome_ko_matrix_species_rep_uhgg.csv.gz, data/kegg/
# Output: results/figures/Supplementary_Figure08_Flagellar_Heatmap
# ==============================================================================

# --- 0. Setup & Configuration ---
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(vegan)
  library(ggtext)
  source("scripts/00_kegg_reference.R")  # local KEGG tables (00_fetch_kegg_reference.R)
})

# Load custom styles
source("scripts/00_plot_styles.R")

# Configuration List
CONFIG <- list(
  meta_file    = "data/genomes-all_metadata.tsv.gz",
  ko_matrix    = "data/genome_ko_matrix_species_rep_uhgg.csv.gz",
  outfile      = "results/figures/Supplementary_Figure08_Flagellar_Heatmap",
  target_order = "o__Gastranaerophilales",
  kegg_pathway = "path:map02040"
)

# Initialize directory
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)


# ==============================================================================
# --- Utility Functions ---
# ==============================================================================

#' Gene symbols of the flagellar KOs, from the local KEGG tables
get_flagellar_mapping <- function(pathway_id) {
  kegg_info <- kegg_list_ko()
  names(kegg_info) <- sub("ko:", "", names(kegg_info))

  # Parse KEGG strings (e.g., "fliC, hag; flagellin [KO:K02406]")
  tibble(KO_ID = sub("ko:", "", unname(kegg_link_pathway_ko(pathway_id)))) %>%
    mutate(
      Gene_Symbol = str_extract(kegg_info[KO_ID], "^[^;]+(?=;)") %>% str_split(",") %>% map_chr(~trimws(.x[1])),
      Gene_Symbol = replace_na(Gene_Symbol, "")
    )
}

#' Perform Hierarchical Clustering on Binary Matrix
cluster_elements <- function(mat, margin = 1, method_dist = "jaccard", method_hclust = "ward.D2") {
  target_mat <- if (margin == 1) mat else t(mat)
  dist_obj <- vegdist(target_mat, method = method_dist, binary = TRUE)
  hc_obj <- hclust(dist_obj, method = method_hclust)
  return(rownames(target_mat)[hc_obj$order])
}


# ==============================================================================
# --- Main Pipeline ---
# ==============================================================================

main <- function() {

  # 1. Load Data
  message("=== Step 1: Loading Data ===")

  # 1.1 Metadata
  uhgg_rep <- read_tsv(CONFIG$meta_file, show_col_types = FALSE) %>%
    filter(Genome == Species_rep) %>%
    mutate(
      domain  = str_extract(Lineage, "d__[^;]+"),
      order   = str_extract(Lineage, "o__[^;]+"),
      species = str_extract(Lineage, "s__[^;]+")
    ) %>%
    filter(domain == "d__Bacteria")

  target_genomes <- uhgg_rep %>%
    filter(order == CONFIG$target_order) %>%
    pull(Species_rep)

  # 1.2 KO Matrix
  message("[-] Loading KO matrix...")
  ko_matrix <- fread(CONFIG$ko_matrix) %>% as.data.frame()
  genome_col <- colnames(ko_matrix)[1]

  ko_mat_binary <- ko_matrix %>%
    filter(!!sym(genome_col) %in% target_genomes) %>%
    column_to_rownames(var = genome_col) %>%
    as.matrix() %>%
    { +(. > 0) } # Convert to binary (0/1)

  # 2. Prepare Flagellar Mapping
  message("=== Step 2: Preparing Flagellar KO Mapping ===")
  ko_mapping <- get_flagellar_mapping(CONFIG$kegg_pathway)

  # Subset matrix to target KOs and remove empty columns
  valid_flag_kos <- intersect(ko_mapping$KO_ID, colnames(ko_mat_binary))
  flag_mat <- ko_mat_binary[, valid_flag_kos, drop = FALSE]
  flag_mat <- flag_mat[, colSums(flag_mat) > 0, drop = FALSE]

  # 3. Clustering & Plotting
  message("=== Step 3: Clustering and Plotting ===")

  # Order genomes (rows) and KOs (cols)
  genome_order <- cluster_elements(flag_mat, margin = 1)
  ko_order     <- cluster_elements(flag_mat, margin = 2)

  # Format data for ggplot
  heatmap_data <- as.data.frame(flag_mat) %>%
    rownames_to_column("Species_rep") %>%
    pivot_longer(cols = -Species_rep, names_to = "KO_ID", values_to = "Presence") %>%
    left_join(select(uhgg_rep, Species_rep, species), by = "Species_rep") %>%
    left_join(ko_mapping, by = "KO_ID") %>%
    mutate(
      Presence      = factor(Presence, levels = c(0, 1)),
      Species_Clean = str_replace(species, "s__", ""),
      Species_Label = if_else(is.na(Species_Clean) | Species_Clean %in% c("NA", ""), Species_rep,
                              sprintf("*%s* (%s)", Species_Clean, Species_rep)),
      Species_rep   = factor(Species_rep, levels = rev(genome_order)),
      KO_ID         = factor(KO_ID, levels = ko_order)
    )

  # Generate Markdown Labels
  x_labels_map <- heatmap_data %>%
    distinct(KO_ID, Gene_Symbol) %>%
    mutate(Label = if_else(
      Gene_Symbol != "",
      sprintf("*%s* (%s)", Gene_Symbol, KO_ID),
      KO_ID
    )) %>%
    pull(Label, name = KO_ID)

  y_labels_map <- heatmap_data %>%
    distinct(Species_rep, Species_Label) %>%
    pull(Species_Label, name = Species_rep)

  # Create Plot
  p_heatmap <- ggplot(heatmap_data, aes(x = KO_ID, y = Species_rep, fill = Presence)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_manual(
      values = c("0" = "grey95", "1" = "#4DBBD5"),
      labels = c("Absent", "Present"),
      name = "Gene Presence"
    ) +
    scale_y_discrete(labels = y_labels_map) +
    scale_x_discrete(labels = x_labels_map) +
    labs(
      title = "Presence/Absence of Flagellar KOs in Gastranaerophilales",
      x = "Flagellar Genes (Clustered)",
      y = "Species Representative"
    ) +
    theme_nature(base_size = 6) +
    theme(
      axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.text.y = element_markdown(size = 6),
      panel.grid  = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      legend.position = "bottom",
      plot.title = element_text(size = 7, face = "plain")
    )

  # Save Outputs
  save_supp_figure(p_heatmap, CONFIG$outfile, width = 180, height = 220)

  message("=== Pipeline Completed Successfully ===")
}

# Run the pipeline
main()
