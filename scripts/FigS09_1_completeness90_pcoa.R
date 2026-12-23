# ==============================================================================
# Script: FigS09_1_completeness90_pcoa.R
# Description: Same analysis as 13_Fig4a_genome_ko_pcoa.R, restricted to genomes
#              with CheckM completeness > 90%. Saves panel a of Supplementary Figure 9;
#              FigS09_2_completeness90_enrichment.R combines it with panels b, c.
# Input: data/genomes-all_metadata.tsv.gz, data/genome_ko_matrix_species_rep_uhgg.csv.gz
# Output: results/figures/_panels/Supplementary_Figure09a_Completeness90_PCoA.rds
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)
library(data.table)
library(vegan)
library(ggtext)
source("scripts/00_plot_styles.R")

# Set directories
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# Input Files & Parameters
COMPLETENESS_CUTOFF <- 90
file_uhgg_meta <- "data/genomes-all_metadata.tsv.gz"
file_ko_matrix <- "data/genome_ko_matrix_species_rep_uhgg.csv.gz"

# ==============================================================================
# 1. UHGG Metadata & Taxonomy Preparation
# ==============================================================================
cat("=== Step 1: Preparing Metadata and Taxonomy ===\n")

Sys.setenv(VROOM_CONNECTION_SIZE = 5000000)

uhgg_data <- read_tsv(file_uhgg_meta, show_col_types = FALSE)

# Clean UHGG (Keep only Species Representatives)
uhgg_rep <- uhgg_data %>%
  filter(Genome == Species_rep) %>%
  mutate(
    gtdb_species = str_remove(str_extract(Lineage, "s__[^;]+"), "s__"),
    domain = str_extract(Lineage, "d__[^;]+"),
    phylum = str_extract(Lineage, "p__[^;]+")
  )

# ==============================================================================
# 2. Load Pre-computed KO Matrix
# ==============================================================================
cat("=== Step 2: Loading KO Matrix ===\n")

if (!file.exists(file_ko_matrix)) {
  stop(sprintf("Error: Pre-computed KO matrix not found at %s", file_ko_matrix))
}

ko_matrix <- data.table::fread(file_ko_matrix) %>% as.data.frame()

# ==============================================================================
# 3. PCoA Calculation (Jaccard Distance)
# ==============================================================================
cat("=== Step 3: Calculating PCoA ===\n")

# Filter for Bacteria only, restricted to high-completeness genomes
bacterial_genomes <- uhgg_rep %>%
  filter(domain == "d__Bacteria", Completeness > COMPLETENESS_CUTOFF) %>%
  pull(Species_rep) %>%
  unique()

valid_genomes <- intersect(bacterial_genomes, ko_matrix$Genome)
cat(sprintf("Running ordination on %d bacterial genomes (completeness > %d%%; %d Gastranaerophilales)...\n",
            length(valid_genomes), COMPLETENESS_CUTOFF,
            sum(str_detect(uhgg_rep$Lineage[uhgg_rep$Species_rep %in% valid_genomes], "o__Gastranaerophilales"))))

# Prepare numeric matrix
bacteria_ko_numeric <- ko_matrix %>%
  filter(Genome %in% valid_genomes) %>%
  column_to_rownames("Genome") %>%
  as.matrix()

# Remove empty columns (KOs not present in this subset)
bacteria_ko_numeric <- bacteria_ko_numeric[, colSums(bacteria_ko_numeric) > 0]

# Calculate Jaccard distance (binary = TRUE ignores copy numbers, focusing on presence/absence)
dist_jaccard <- vegdist(bacteria_ko_numeric, method = "jaccard", binary = TRUE)

# Run PCoA
pcoa_res <- cmdscale(dist_jaccard, k = 2, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_res$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$Genome <- rownames(pcoa_df)

# Calculate explained variance
pcoa_eig <- pcoa_res$eig
pcoa_var <- pcoa_eig / sum(pcoa_eig)
pcoa_label_x <- sprintf("PCoA1 (%.1f%%)", pcoa_var[1] * 100)
pcoa_label_y <- sprintf("PCoA2 (%.1f%%)", pcoa_var[2] * 100)

# ==============================================================================
# 4. Visualization
# ==============================================================================
cat("=== Step 4: Generating Figure ===\n")

# Top phyla defined on all bacterial genomes so that colours match Figure 4a
phylum_counts <- uhgg_rep %>%
  filter(domain == "d__Bacteria", Species_rep %in% ko_matrix$Genome) %>%
  mutate(Phylum_clean = str_remove(phylum, "p__")) %>%
  count(Phylum_clean, sort = TRUE)

top_n <- 10
top_phyla <- head(phylum_counts$Phylum_clean, top_n)

# Combine PCoA coordinates with Taxonomy and prepare highlighting
plot_data <- pcoa_df %>%
  inner_join(uhgg_rep %>% select(Genome = Species_rep, phylum), by = "Genome") %>%
  mutate(
    Phylum_clean = str_remove(phylum, "p__"),
    Phylum_Group = if_else(Phylum_clean %in% top_phyla, Phylum_clean, "Other Phyla"),
    Phylum_Group = factor(Phylum_Group, levels = c(sort(top_phyla), "Other Phyla"))
  ) %>%
  mutate(Sort_Order = case_when(
    Phylum_Group == "Other Phyla" ~ 1,
    Phylum_Group == "Cyanobacteria" ~ 3,
    TRUE ~ 2
  )) %>%
  arrange(Sort_Order)

existing_master <- phylum_master_colors[names(phylum_master_colors) %in% top_phyla]
missing_names <- setdiff(top_phyla, names(phylum_master_colors))

if(length(missing_names) > 0) {
  extra_cols <- taxa_colors_20[1:length(missing_names)]
  names(extra_cols) <- missing_names
  final_palette <- c("Other Phyla" = "grey85", existing_master, extra_cols)
} else {
  final_palette <- c("Other Phyla" = "grey85", existing_master)
}

# Label position: just below left of the circled cluster
cyano_pts <- filter(plot_data, Phylum_Group == "Cyanobacteria")
cyano_label <- list(x = min(cyano_pts$PCoA1) + 0.004,
                    y = min(cyano_pts$PCoA2) - 0.012)

# Plot
p_fig4a <- ggplot(plot_data, aes(x = PCoA1, y = PCoA2, color = Phylum_Group)) +

  geom_vline(xintercept = 0, color = "gray90", linetype = "dashed", linewidth = 0.25) +
  geom_hline(yintercept = 0, color = "gray90", linetype = "dashed", linewidth = 0.25) +
  stat_ellipse(
    data = filter(plot_data, Phylum_Group == "Cyanobacteria"),
    aes(group = Phylum_Group, color = Phylum_Group),
    geom = "polygon",
    level = 0.99,
    fill = NA,
    linewidth = 0.3,
    linetype = "solid",
    alpha = 0.1,
    show.legend = FALSE
  ) +
  geom_point(alpha = 0.5, size = 0.8, stroke = 0) +

  annotate("richtext", x = cyano_label$x, y = cyano_label$y,
           label = "Cyanobacteria<br>(<i>Gastranaerophilales</i>)",
           hjust = 1, vjust = 1, halign = 0.5, lineheight = 1, size = 6 / .pt,
           fill = NA, label.colour = NA, label.padding = unit(0, "pt"),
           color = final_palette[["Cyanobacteria"]]) +
  scale_color_manual(values = final_palette) +

  labs(
    x = pcoa_label_x,
    y = pcoa_label_y,
    color = "Phylum"
  ) +

  theme_nature() +
  theme(
    legend.position = c(0.99, 0.01),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    legend.key.size = unit(2, "mm"),
    legend.direction = "vertical",
    legend.text = element_text(size = 5),
    legend.title = element_text(size = 6, face = "bold"),
    legend.margin = margin(l = 1),
    plot.margin = margin(t = 2, r = 2, b = 2, l = 2)
  ) +
  guides(color = guide_legend(ncol = 1,
                              byrow = TRUE,
                              title.position = "top",
                              override.aes = list(size = 1.5, alpha = 1)
                              ))

# Save panel a of Supplementary Figure 9
dir.create("results/figures/_panels", showWarnings = FALSE, recursive = TRUE)
saveRDS(p_fig4a, "results/figures/_panels/Supplementary_Figure09a_Completeness90_PCoA.rds")

cat("Saved panel a of Supplementary Figure 9.\n")
