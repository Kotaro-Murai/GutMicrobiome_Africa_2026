# Gut Microbiome Africa 2026

R scripts and processed data for the study "Global-scale microbiome analyses identify an unexplored gut cyanobacterial lineage enriched in African populations".

## Usage

Run the scripts from the repository root:

```bash
Rscript scripts/00_fetch_kegg_reference.R   # once, downloads KEGG tables to data/kegg/
Rscript scripts/01_Fig1a_sample_map.R
```

Figures and tables are written to `results/`.

## Scripts

- `00_*`: shared functions and data preparation
- `01_*`–`16_*`: main figures
- `FigS*`, `TableS*`: supplementary figures and tables

Some scripts use the output of earlier ones; running them in file-name order works. The header of each script lists its input and output.

## Requirements

R 4.3.3 with tidyverse, data.table, countrycode, httr2, xml2, lmerTest, emmeans, broom, broom.mixed, psych, vegan, future, furrr, clusterProfiler, KEGGREST, ape, rotl, treeio, ggtree, ggtreeExtra, dendextend, patchwork, ggpubr, ggrepel, ggtext, ggnewscale, ggh4x, ggthemes, scales, RColorBrewer, sf, rnaturalearth and rnaturalearthdata.
