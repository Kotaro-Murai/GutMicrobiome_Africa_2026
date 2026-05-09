# Gut Microbiome Africa 2026

This repository contains the R scripts used for the statistical analysis and visualization in the "Global-scale microbiome analyses identify an ancestral gut cyanobacterial lineage enriched in African populations" study. 

## Overview
This repository provides:
- R scripts implementing all statistical analyses described in the study.
- Figure- and table-generating scripts corresponding to the manuscript.
- A transparent and reproducible analysis workflow.

## Repository Structure
```text
.
├── data/           
├── results/        # Generated outputs
│   ├── figures/    # Main and supplementary figures
│   └── tables/     # Supplementary tables
├── scripts/
│   ├── 00_disease_data_process.R
│   ├── 00_prepare_16s_data.R
│   ├── 00_plot_styles.R
│   ├── 01_map_metagenome_data.R
│   ├── 02_pca_country.R
│   ├── 03_alpha_diversity.R
│   ├── 04_taxa_composition.R
│   ├── 05_lmm_species_volcano.R
│   ├── 06_lollipop_species.R
│   ├── 07_phylogenetic_tree_barplot.R
│   ├── 08_lmm_higher_ranks.R
│   ├── 09_Metalog_map_Gastranaerophilales.R
│   ├── 10_16s_map_Gastranaerophilales.R
│   ├── 11_lifestyle_location.R
│   ├── 12_Gastranaerophilales_lmm_cofactor.R
│   ├── 13_food_correlation.R
│   ├── 14_pcoa_Cyanobacteria_UHGG.R
│   ├── 15_functional_enrichment_gastranaerophilales.R
│   ├── 16_phylogeny_gastranaerophilales.R
│   ├── 17_environmental_Gastranaerophilales.R
│   ├── Supple_lifestyle_location_prevalence.R
│   ├── Supple_plot_flagellar_heatmap.R      
│   └── Supple_phylogenetic_distribution.R          
└── README.md


## System Requirements
All statistical analyses and visualizations were performed using **R version 4.3.3**. 
The following R packages were used in this study: 
tidyverse (v2.0.0); patchwork (v1.3.1); ggpubr (v0.6.1); rnaturalearth (v1.0.1); sf (v1.0.21); vegan (v2.7-1); lme4 (v1.1.37); lmerTest (v3.1.3); emmeans (v1.11.1); ggtree (v3.10.1); ggtreeExtra (v1.12.0); psych (v2.5.6); clusterProfiler (v4.10.1); KEGGREST (v1.42.0); rotl (v3.1.0); and ape (v5.8.1).