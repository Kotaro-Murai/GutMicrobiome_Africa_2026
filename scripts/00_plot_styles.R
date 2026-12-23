# ==============================================================================
# Script: 00_plot_styles.R
# Description: Common theme, color palettes and helpers for the figures.
#              Usage: source("scripts/00_plot_styles.R")
# ==============================================================================

library(ggplot2)
library(ggthemes)
library(RColorBrewer)

# --- Color palettes ---

# Phyla
phylum_master_colors <- c(
  "Firmicutes"        = "#FCCDE5",
  "Firmicutes_A"      = "#E8C5D0",
  "Firmicutes_B"      = "#D7C5D0",
  "Firmicutes_C"      = "#C28B99",
  "Bacteroidota"      = "#9DBAA6",
  "Proteobacteria"    = "#8C6BB1",
  "Actinobacteriota"  = "#E6C86E",
  "Verrucomicrobiota" = "#6BAED6",
  "Cyanobacteria"     = "#009E73",
  "Campylobacterota"  = "#FDB462",
  "Desulfobacterota"  = "#B3DE69",
  "Elusimicrobiota"   = "#BC80BD",
  "Synergistota"      = "#CCEBC5",
  "Fusobacteriota"    = "#FFED6F",
  "Spirochaetota"     = "#CC6677",
  "Others"            = "grey85",
  "Unassigned"        = "grey85"
)


# Other taxa (bar plots)
pal_tableau <- tableau_color_pal("Tableau 20")
taxa_colors_20 <- pal_tableau(20)

# --- Theme ---
theme_nature <- function(base_size = 6) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(size = base_size, color = "black"),
      axis.text = element_text(size = base_size, color = "black"),
      axis.title = element_text(size = base_size),
      plot.title = element_text(size = base_size + 1, hjust = 0),

      line = element_line(linewidth = 0.25),
      rect = element_rect(linewidth = 0.25),
      axis.ticks = element_line(linewidth = 0.25),
      panel.border = element_rect(linewidth = 0.35, fill = NA),

      panel.grid.major = element_line(linewidth = 0.15, color = "grey90"),
      panel.grid.minor = element_blank(),

      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),

      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA)
    )
}


# Population groups
group_colors <- c(
  "Industrialized" = "#56B4E9",
  "Other Non-Industrialized" = "#009E73",
  "Other\nNon-Industrialized" = "#009E73",
  "Sub-Saharan Africa" = "#E69F00"
)

# LMM results
LMM_colors <- c(
  "Not significant" = "#9CA3AF",
  "Depleted"        = "#C0DDF0",
  "Enriched"        = "#FFB0B0"
)

# Lifestyle categories
lifestyle_colors <- c(
  "Hunter-gatherer"              = "#b3e2cd",
  "Rural_agrarian / traditional" = "#fdcdac",
  "Peri-urban / semi-urban"      = "#cbd5e8",
  "Urban"                        = "#f4cae4"
)

# ==============================================================================
# Helpers for the supplementary figures
# Width 90, 120 or 180 mm; text 6 pt; panel letters bold 10 pt
# ==============================================================================
supp_tag_theme <- theme(plot.tag = element_text(size = 10, face = "bold"),
                        plot.tag.position = c(0, 1))

supp_strip_theme <- theme(
  strip.text = element_text(size = 6, face = "plain", color = "black",
                            margin = margin(t = 2, b = 2)),
  strip.background = element_rect(fill = "grey90", color = "grey60", linewidth = 0.25)
)

supp_panel_title <- theme(plot.title = element_text(size = 7, face = "plain", hjust = 0),
                          plot.title.position = "panel")

# Lifestyle labels for display (underscore removed)
lifestyle_display <- c(
  "Hunter-gatherer"              = "Hunter-gatherer",
  "Rural_agrarian / traditional" = "Rural agrarian / traditional",
  "Peri-urban / semi-urban"      = "Peri-urban / semi-urban",
  "Urban"                        = "Urban"
)

# Save a supplementary figure as PDF (vector) and PNG (300 dpi).
# PDF device: quartz on macOS (even letter spacing at small text sizes),
# cairo_pdf elsewhere. Both handle Unicode and markdown labels.
supp_pdf_device <- if (capabilities("aqua")) {
  function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
} else {
  grDevices::cairo_pdf
}
save_supp_figure <- function(plot, outfile, width, height) {
  stopifnot(width %in% c(90, 120, 180))
  ggplot2::ggsave(paste0(outfile, ".pdf"), plot, width = width, height = height,
                  units = "mm", device = supp_pdf_device, bg = "white")
  ggplot2::ggsave(paste0(outfile, ".png"), plot, width = width, height = height,
                  units = "mm", dpi = 300, bg = "white")
}
