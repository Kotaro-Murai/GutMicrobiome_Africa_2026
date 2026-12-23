# ==============================================================================
# Script: FigS10_vampirovibrionia.R
# Author: Kotaro Murai
# Description: KO repertoires within the class Vampirovibrionia (GTDB species
#              representatives): Gastranaerophilales vs the other orders
#              (Supplementary Figure 10).
#              Pooled comparison: vs all other orders together (Fisher's exact test, BH;
#              enriched = FDR < 0.05 and prevalence difference > 0.3).
#              Order-resolved comparison: a KO is Gastranaerophilales-specific if it is
#              enriched against every order with >= 5 genomes and absent from smaller orders.
#              Panels: a PCoA of KO presence/absence; b mean coverage of the Figure 4b
#              pathways per order; c prevalence of the Figure 4c KOs per order; d prevalence
#              of the top 10 Gastranaerophilales-specific KOs per order.
# Input: data/vampirovibrionia_representatives.tsv, data/genome_ko_presence_absence.tsv
#        data/manual_ko_labels.csv, data/kegg/
#        results/tables/Supplementary_Table15_KEGG_Enrichment.csv (from 14)
#        results/tables/Supplementary_Table16_KO_Stats.csv (from 14)
# Output: results/figures/Supplementary_Figure10_Vampirovibrionia
#         results/tables/Supplementary_Table18_Vampirovibrionia_Genomes.csv
#         results/tables/Supplementary_Table_Vampirovibrionia_KO_Stats.csv
#         results/tables/Supplementary_Table_Vampirovibrionia_KEGG_Enrichment.csv
#         results/tables/Supplementary_Table_Vampirovibrionia_Pathway_Coverage.csv
# Run after: 14_Fig4bc_functional_enrichment.R
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)
library(data.table)
library(vegan)
library(clusterProfiler)
source("scripts/00_kegg_reference.R")  # local KEGG tables (00_fetch_kegg_reference.R)
library(patchwork)
library(ggtext)

source("scripts/00_plot_styles.R")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Input Files & Parameters
file_meta <- "data/vampirovibrionia_representatives.tsv"
file_ko_matrix <- "data/genome_ko_presence_absence.tsv"
file_manual_labels <- "data/manual_ko_labels.csv"
file_fig4b_enrich <- "results/tables/Supplementary_Table15_KEGG_Enrichment.csv"  # from 14_*.R
file_fig4c_stats <- "results/tables/Supplementary_Table16_KO_Stats.csv"          # from 14_*.R

TARGET_ORDER <- "Gastranaerophilales"
MIN_ORDER_GENOMES <- 5     # smaller orders are not tested; a specific KO must be absent from them
SIG_FDR <- 0.05
SIG_DIFF <- 0.30

# ==============================================================================
# 1. Load Data
# ==============================================================================
cat("=== Step 1: Loading Data ===\n")

meta <- read_tsv(file_meta, show_col_types = FALSE) %>%
  filter(Class == "Vampirovibrionia") %>%
  distinct(Genome_accession, .keep_all = TRUE)

ko_matrix <- fread(file_ko_matrix) %>% as.data.frame()
genome_col <- colnames(ko_matrix)[1]

ko_mat <- ko_matrix %>%
  filter(.data[[genome_col]] %in% meta$Genome_accession) %>%
  column_to_rownames(genome_col) %>%
  as.matrix()
ko_mat <- +(ko_mat > 0)
ko_mat <- ko_mat[, colSums(ko_mat) > 0, drop = FALSE]

meta <- meta %>% slice(match(rownames(ko_mat), Genome_accession))
stopifnot(identical(meta$Genome_accession, rownames(ko_mat)))

order_counts <- meta %>% count(Order, name = "N_genomes") %>% arrange(desc(N_genomes))
print(order_counts)

comparator_orders <- order_counts %>%
  filter(Order != TARGET_ORDER, N_genomes >= MIN_ORDER_GENOMES) %>%
  pull(Order)

small_orders <- order_counts %>%
  filter(Order != TARGET_ORDER, N_genomes < MIN_ORDER_GENOMES) %>%
  pull(Order)

cat(sprintf("Genomes: %d; KOs: %d; comparator orders: %s; small orders (absence rule): %s\n",
            nrow(ko_mat), ncol(ko_mat), paste(comparator_orders, collapse = ", "),
            paste(small_orders, collapse = ", ")))

# ==============================================================================
# 2. Comparison Functions
# ==============================================================================

# Fisher's exact test of KO presence between two genome sets
compare_groups <- function(mat, in_idx, out_idx) {
  a <- colSums(mat[in_idx, , drop = FALSE]);  n1 <- sum(in_idx)
  c <- colSums(mat[out_idx, , drop = FALSE]); n2 <- sum(out_idx)
  p <- vapply(seq_along(a), function(i) {
    fisher.test(matrix(c(a[i], n1 - a[i], c[i], n2 - c[i]), nrow = 2, byrow = TRUE))$p.value
  }, numeric(1))
  tibble(
    KO_ID = colnames(mat),
    Prev_in = a / n1,
    Prev_out = c / n2,
    Diff = a / n1 - c / n2,
    P_value = p,
    FDR = p.adjust(p, method = "BH")
  )
}

# Pooled and order-resolved comparisons
run_comparison <- function(meta_sub, mat_sub) {
  is_target <- meta_sub$Order == TARGET_ORDER

  pooled <- compare_groups(mat_sub, is_target, !is_target) %>%
    transmute(
      KO_ID,
      Prevalence_Gastranaerophilales = Prev_in,
      Prevalence_Other_Vampirovibrionia = Prev_out,
      Pooled_Difference = Diff,
      Pooled_P = P_value,
      Pooled_FDR = FDR,
      Pooled_Enriched = FDR < SIG_FDR & Diff > SIG_DIFF
    )

  per_order <- map_dfr(comparator_orders, function(ord) {
    compare_groups(mat_sub, is_target, meta_sub$Order == ord) %>%
      transmute(KO_ID, Order = ord, Prevalence = Prev_out, Difference = Diff, FDR,
                Enriched = FDR < SIG_FDR & Diff > SIG_DIFF)
  })

  per_order_summary <- per_order %>%
    group_by(KO_ID) %>%
    summarise(
      N_Orders_Enriched_Against = sum(Enriched),
      Orders_Not_Exceeded = paste(Order[!Enriched], collapse = "; "),
      Min_Difference_vs_Orders = min(Difference),
      Max_FDR_vs_Orders = max(FDR),
      .groups = "drop"
    )

  per_order_wide <- per_order %>%
    select(KO_ID, Order, Prevalence, FDR) %>%
    pivot_wider(names_from = Order, values_from = c(Prevalence, FDR), names_sep = "_")

  # Orders with < MIN_ORDER_GENOMES genomes: number of genomes carrying the KO
  small_idx <- meta_sub$Order %in% small_orders
  small_present <- tibble(KO_ID = colnames(mat_sub),
                          N_Small_Order_Genomes_With_KO = colSums(mat_sub[small_idx, , drop = FALSE]))

  pooled %>%
    left_join(per_order_summary, by = "KO_ID") %>%
    left_join(per_order_wide, by = "KO_ID") %>%
    left_join(small_present, by = "KO_ID") %>%
    mutate(
      Order_Resolved_Specific = Pooled_Enriched &
        N_Orders_Enriched_Against == length(comparator_orders) &
        N_Small_Order_Genomes_With_KO == 0,
      Category = case_when(
        Order_Resolved_Specific ~ "Gastranaerophilales-specific",
        Pooled_Enriched ~ "Pooled only (shared with other orders)",
        TRUE ~ "Not enriched"
      )
    ) %>%
    arrange(desc(Order_Resolved_Specific), desc(Pooled_Enriched), Pooled_FDR)
}

# ==============================================================================
# 3. KO Statistics
# ==============================================================================
cat("=== Step 3: KO Statistics ===\n")

stats_all <- run_comparison(meta, ko_mat)

write_csv(stats_all, "results/tables/Supplementary_Table_Vampirovibrionia_KO_Stats.csv")

# Order-level KO prevalence (all orders, incl. those below MIN_ORDER_GENOMES);
# used for the heatmaps only
order_prevalence <- map_dfr(sort(unique(meta$Order)), function(ord) {
  idx <- meta$Order == ord
  tibble(Order = ord, N_genomes = sum(idx), KO_ID = colnames(ko_mat),
         Prevalence = colMeans(ko_mat[idx, , drop = FALSE]))
})

# ==============================================================================
# 4. KEGG Pathway Enrichment (pooled vs order-resolved KO sets)
# ==============================================================================
cat("=== Step 4: KEGG Enrichment ===\n")

link_ko_path <- kegg_link_ko_pathway()
map_ko_path <- data.frame(pathway_id = sub("path:", "", unname(link_ko_path)),
                          ko_id = sub("ko:", "", names(link_ko_path)))
list_path <- kegg_list_pathway()
map_path_name <- data.frame(pathway_id = sub("path:", "", names(list_path)),
                            pathway_name = unname(list_path))

valid_pathways <- map_ko_path %>%
  filter(str_detect(pathway_id, "^map")) %>%
  count(pathway_id, name = "kegg_size") %>%
  filter(kegg_size <= 500) %>%
  pull(pathway_id)
map_ko_path_clean <- map_ko_path %>% filter(pathway_id %in% valid_pathways)
map_path_name_clean <- map_path_name %>% filter(pathway_id %in% valid_pathways)

run_enrichment <- function(target_kos, background_kos) {
  ek <- enricher(gene = target_kos, universe = background_kos,
                 TERM2GENE = map_ko_path_clean, TERM2NAME = map_path_name_clean,
                 pAdjustMethod = "BH", pvalueCutoff = 1.0, qvalueCutoff = 1.0,
                 minGSSize = 5, maxGSSize = 500)
  if (is.null(ek) || nrow(as.data.frame(ek)) == 0) return(tibble())
  as.data.frame(ek) %>%
    separate(GeneRatio, c("k", "n"), sep = "/", remove = FALSE) %>%
    separate(BgRatio, c("M", "N"), sep = "/", remove = FALSE) %>%
    mutate(across(c(k, n, M, N), as.numeric),
           FoldEnrichment = (k / n) / (M / N)) %>%
    select(-k, -n, -M, -N) %>%
    arrange(pvalue)
}

enrich_sets <- c("Pooled comparison" = "Pooled_Enriched",
                 "Order-resolved" = "Order_Resolved_Specific")

enrich_res <- imap_dfr(enrich_sets, function(col, nm) {
  run_enrichment(stats_all$KO_ID[stats_all[[col]]], stats_all$KO_ID) %>%
    mutate(KO_Set = nm, .before = 1)
})

write_csv(enrich_res, "results/tables/Supplementary_Table_Vampirovibrionia_KEGG_Enrichment.csv")

# ==============================================================================
# 5. Summary (console only) and genome table
# ==============================================================================
summary_df <- tibble(
  Gastranaerophilales_Genomes = sum(meta$Order == TARGET_ORDER),
  Other_Vampirovibrionia_Genomes = sum(meta$Order != TARGET_ORDER),
  Comparator_Orders = paste(sprintf("%s (n=%d)", comparator_orders,
                                    map_int(comparator_orders, ~ sum(meta$Order == .x))),
                            collapse = "; "),
  KOs_Tested = nrow(stats_all),
  Pooled_Enriched_KOs = sum(stats_all$Pooled_Enriched),
  Order_Resolved_Specific_KOs = sum(stats_all$Order_Resolved_Specific)
)
print(summary_df, width = Inf)

# Supplementary Table 18. The isolation source of the Gastranaerophilales genomes
# is added by FigS11_isolation_source.R.
meta %>%
  select(Genome_accession, Completeness, Contamination, Length, GC_content,
         Order, Family, Genus, Species, NCBI_organism_name, NCBI_isolation_source,
         NCBI_country, NCBI_biosample, NCBI_bioproject) %>%
  arrange(Order, Family, Genus, Species) %>%
  write_csv("results/tables/Supplementary_Table18_Vampirovibrionia_Genomes.csv")

# ==============================================================================
# 6. Figures
# ==============================================================================
cat("=== Step 6: Figures ===\n")

order_levels <- order_counts$Order
order_palette <- c(setNames("#008B8B", TARGET_ORDER),
                   setNames(taxa_colors_20[seq_along(setdiff(order_levels, TARGET_ORDER))],
                            setdiff(order_levels, TARGET_ORDER)))
order_labels <- setNames(sprintf("%s (n=%d)", order_counts$Order, order_counts$N_genomes),
                         order_counts$Order)

# --- (a) PCoA ---
pcoa_res <- cmdscale(vegdist(ko_mat, method = "jaccard", binary = TRUE), k = 2, eig = TRUE)
var_exp <- pcoa_res$eig[1:2] / sum(pcoa_res$eig[pcoa_res$eig > 0]) * 100

pcoa_df <- tibble(Genome_accession = rownames(pcoa_res$points),
                  PCoA1 = pcoa_res$points[, 1], PCoA2 = pcoa_res$points[, 2]) %>%
  left_join(meta %>% select(Genome_accession, Order), by = "Genome_accession") %>%
  mutate(Order = factor(Order, levels = order_levels)) %>%
  arrange(Order == TARGET_ORDER)

p_pcoa <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Order)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(values = order_palette, labels = order_labels) +
  labs(x = sprintf("PCoA1 (%.1f%%)", var_exp[1]), y = sprintf("PCoA2 (%.1f%%)", var_exp[2]),
       color = NULL) +
  guides(color = guide_legend(override.aes = list(size = 1.5, alpha = 1), nrow = 4)) +
  theme_nature(base_size = 6) +
  # Legend below the panel, without taking layout space
  theme(legend.text = element_text(size = 6), legend.position = "inside",
        legend.position.inside = c(0.35, -0.2), legend.justification = c(0.5, 1),
        legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank())

# --- (c, d) Order-level KO prevalence heatmaps ---
# (c) KOs shown in Figure 4c; (d) top Gastranaerophilales-specific KOs (ranked by
# the smallest prevalence difference against any order)
manual_labels <- read_csv(file_manual_labels, show_col_types = FALSE)

# Labels longer than `width` characters are folded into two lines at the space that
# gives the most even lines (never inside the gene name), to keep the panels wide
wrap_label <- function(label, width = 32) {
  map_chr(label, function(x) {
    if (nchar(str_remove_all(x, "\\*")) <= width) return(x)
    spaces <- str_locate_all(x, " ")[[1]][, "start"]
    gene_end <- coalesce(str_locate(x, " \\(")[1, "start"], 0L)
    spaces <- spaces[spaces >= gene_end]
    if (length(spaces) == 0) return(x)
    pos <- spaces[which.min(abs(2 * spaces - nchar(x)))]
    paste0(str_sub(x, 1, pos - 1), "<br>", str_sub(x, pos + 1))
  })
}

# "*gene* (short description)" from data/manual_ko_labels.csv, as in Figure 4c
ko_label <- function(ko) {
  label <- manual_labels$Manual_Label[match(ko, manual_labels$KO)]
  if (anyNA(label)) {
    stop("Add a label to ", file_manual_labels, " for: ", paste(ko[is.na(label)], collapse = ", "))
  }
  wrap_label(label)
}

order_short <- setNames(sprintf("%s (%d)", order_counts$Order, order_counts$N_genomes),
                        order_counts$Order)

plot_prevalence_heatmap <- function(ko_labels, prev_df = order_prevalence) {
  heat_df <- prev_df %>%
    filter(KO_ID %in% ko_labels$KO_ID) %>%
    left_join(ko_labels, by = "KO_ID") %>%
    mutate(Order = factor(Order, levels = order_levels),
           Label = factor(Label, levels = rev(unique(ko_labels$Label))))

  ggplot(heat_df, aes(Order, Label, fill = Prevalence * 100)) +
    geom_tile(color = "white", linewidth = 0.2) +
    geom_text(aes(label = round(Prevalence * 100)), size = 6 / .pt) +
    scale_fill_gradient(low = "grey97", high = "#008B8B", limits = c(0, 100),
                        name = "Prevalence (%)") +
    scale_x_discrete(labels = order_short) +
    labs(x = NULL, y = NULL) +
    theme_nature(base_size = 6) +
    theme(axis.text.y = element_markdown(size = 6, hjust = 1, halign = 1, lineheight = 1),
          axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
          legend.position = "bottom",
          legend.key.height = grid::unit(2, "mm"))
}

# Same KO selection as Figure 4c (FDR < 0.05, top 10 by prevalence difference)
stopifnot(file.exists(file_fig4c_stats))
fig4c_kos <- read_csv(file_fig4c_stats, show_col_types = FALSE) %>%
  filter(Genome_Set == "All genomes", FDR < 0.05) %>%
  slice_max(Prevalence_Difference, n = 10, with_ties = FALSE) %>%
  select(KO_ID) %>%
  left_join(stats_all %>% select(KO_ID, Category, Pooled_Difference), by = "KO_ID") %>%
  # Gastranaerophilales-specific KOs in bold
  mutate(Label = ko_label(KO_ID),
         Label = if_else(Category == "Gastranaerophilales-specific",
                         paste0("**", Label, "**"), Label)) %>%
  arrange(Category != "Gastranaerophilales-specific", desc(Pooled_Difference)) %>%
  select(KO_ID, Label)

top_specific_kos <- stats_all %>%
  filter(Order_Resolved_Specific) %>%
  slice_max(Min_Difference_vs_Orders, n = 10, with_ties = FALSE) %>%
  transmute(KO_ID, Label = ko_label(KO_ID))

# --- (b) Figure 4b pathways across orders ---
# Same pathway selection as Figure 4b (FDR < 0.05, top 10 by fold enrichment).
# Per genome: fraction of the pathway's Figure 4b-enriched KOs that is present;
# averaged within each order. KOs absent from all Vampirovibrionia count as 0.
stopifnot(file.exists(file_fig4b_enrich))
fig4b_paths <- read_csv(file_fig4b_enrich, show_col_types = FALSE) %>%
  filter(Genome_Set == "All genomes", p.adjust < 0.05) %>%
  arrange(FoldEnrichment) %>%
  slice_tail(n = 10) %>%
  arrange(desc(FoldEnrichment)) %>%
  select(Pathway_ID = ID, Pathway = Description, Fig4b_FoldEnrichment = FoldEnrichment,
         Fig4b_FDR = p.adjust, geneID)

pathway_coverage <- fig4b_paths %>%
  mutate(KOs = str_split(geneID, "/")) %>%
  select(Pathway_ID, KOs) %>%
  pmap_dfr(function(Pathway_ID, KOs) {
    present <- intersect(KOs, colnames(ko_mat))
    cov <- rowSums(ko_mat[, present, drop = FALSE]) / length(KOs)
    tibble(Pathway_ID, N_Fig4b_KOs = length(KOs),
           N_Fig4b_KOs_in_Vampirovibrionia = length(present),
           Order = meta$Order, Coverage = cov)
  }) %>%
  group_by(Pathway_ID, N_Fig4b_KOs, N_Fig4b_KOs_in_Vampirovibrionia, Order) %>%
  summarise(N_genomes = n(), Mean_Coverage = mean(Coverage),
            Median_Coverage = median(Coverage), .groups = "drop")

vampiro_path_fdr <- enrich_res %>%
  select(KO_Set, ID, p.adjust) %>%
  pivot_wider(names_from = KO_Set, values_from = p.adjust) %>%
  rename(Pathway_ID = ID, Vampirovibrionia_Pooled_FDR = `Pooled comparison`,
         Vampirovibrionia_Order_Resolved_FDR = `Order-resolved`)

fig4b_paths %>%
  select(-geneID) %>%
  left_join(pathway_coverage, by = "Pathway_ID") %>%
  left_join(vampiro_path_fdr, by = "Pathway_ID") %>%
  write_csv("results/tables/Supplementary_Table_Vampirovibrionia_Pathway_Coverage.csv")

# Bold: FDR < 0.05 also against the other Vampirovibrionia
fig4b_path_labels <- fig4b_paths %>%
  left_join(vampiro_path_fdr, by = "Pathway_ID") %>%
  mutate(Label = wrap_label(Pathway),
         Label = if_else(coalesce(Vampirovibrionia_Pooled_FDR < SIG_FDR, FALSE),
                         paste0("**", Label, "**"), Label)) %>%
  select(KO_ID = Pathway_ID, Label)

p_heat_fig4b <- plot_prevalence_heatmap(
  fig4b_path_labels,
  prev_df = pathway_coverage %>% transmute(KO_ID = Pathway_ID, Order, Prevalence = Mean_Coverage))

p_heat_fig4c <- plot_prevalence_heatmap(fig4c_kos)
p_heat_specific <- plot_prevalence_heatmap(top_specific_kos)

# One prevalence legend for b-d, below the KO names of d; the left margin
# of the KO names separates them from the panel letter
prev_legend_below_d <- theme(
  axis.text.y = element_markdown(margin = margin(r = 1.2, l = 8)),
  legend.position = "inside", legend.position.inside = c(-0.24, -0.12),
  legend.justification = c(1, 1), legend.direction = "horizontal",
  legend.title.position = "top", legend.title = element_text(size = 6, hjust = 0),
  legend.key.width = unit(4, "mm"), legend.key.height = unit(2, "mm"),
  legend.margin = margin(0, 0, 0, 0), legend.background = element_blank())
no_legend <- theme(legend.position = "none")
# 2 x 2 grid; free(type = "label") keeps the PCoA axis titles next to its axes
p_combined <- wrap_plots(A = free(p_pcoa, type = "label"), B = p_heat_fig4b + no_legend,
                         C = p_heat_fig4c + no_legend, D = p_heat_specific + prev_legend_below_d,
                         design = "AB\nCD", heights = c(1, 1)) +
  plot_annotation(tag_levels = "a") &
  supp_tag_theme

outfile <- "results/figures/Supplementary_Figure10_Vampirovibrionia"
save_supp_figure(p_combined, outfile, width = 180, height = 165)

cat("Successfully saved Vampirovibrionia comparative analysis!\n")
