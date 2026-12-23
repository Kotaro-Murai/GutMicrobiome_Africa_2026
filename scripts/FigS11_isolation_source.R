# ==============================================================================
# Script: FigS11_isolation_source.R
# Author: Kotaro Murai
# Description: KO repertoires of human-derived vs non-human-derived (animal,
#              environment) Gastranaerophilales genomes (GTDB species representatives)
#              (Supplementary Figure 11).
#              1. BioSample attributes from NCBI (read from the local file if it exists,
#              otherwise downloaded).
#              2. Isolation source of each genome (Human / Animal / Environment / Unknown)
#              by priority: host > metagenome source > isolation source (BioSample, then
#              GTDB) > env_*. Unresolved genomes take the source of their parent
#              sample(s) if all agree, then the BioProject description.
#              3. KO comparison (Fisher's exact test, BH; FDR < 0.05 and |prevalence
#              difference| > 0.3): Human vs Non-human, vs Animal and vs Environment.
#              4. KEGG pathway enrichment of the human-enriched / human-depleted KOs.
#              5. Figure.
# Input: data/vampirovibrionia_representatives.tsv, data/genome_ko_presence_absence.tsv
#        data/gastranaerophilales_biosample_attributes.csv
#        data/kegg/
# Output: results/figures/Supplementary_Figure11_Source_Comparison
#         results/tables/Supplementary_Table_Isolation_Source.csv
#         results/tables/Supplementary_Table_Source_KO_Stats.csv
#         results/tables/Supplementary_Table_Gastranaerophilales_Source_KEGG_Enrichment.csv
#         results/tables/Supplementary_Table18_Vampirovibrionia_Genomes.csv (adds isolation source)
# Run after: FigS10_vampirovibrionia.R
# ==============================================================================

# --- 0. Setup and Libraries ---
library(tidyverse)
library(data.table)
library(httr2)
library(xml2)
library(vegan)
library(clusterProfiler)
source("scripts/00_kegg_reference.R")  # local KEGG tables (00_fetch_kegg_reference.R)
library(patchwork)

source("scripts/00_plot_styles.R")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)

# Input Files & Parameters
file_meta <- "data/vampirovibrionia_representatives.tsv"
file_ko_matrix <- "data/genome_ko_presence_absence.tsv"
file_biosample <- "data/gastranaerophilales_biosample_attributes.csv"

TARGET_ORDER <- "Gastranaerophilales"
SIG_FDR <- 0.05
SIG_DIFF <- 0.30
MIN_PREV_TEST <- 0.10      # test KOs present in > 10% of genomes in either group (cf. 14)
COMPLETENESS_CUTOFF <- 90  # sensitivity analysis

# ==============================================================================
# 1. Load Data & BioSample Attributes
# ==============================================================================
cat("=== Step 1: Loading Data ===\n")

meta <- read_tsv(file_meta, show_col_types = FALSE) %>%
  filter(Order == TARGET_ORDER) %>%
  distinct(Genome_accession, .keep_all = TRUE)

eutils <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# Parent samples of a few genomes are given only as SRA accessions in the title
sra_to_biosample <- function(sra_acc) {
  map_chr(sra_acc, function(a) {
    uid <- request(paste0(eutils, "esearch.fcgi")) %>%
      req_url_query(db = "sra", term = paste0(a, "[Accession]")) %>%
      req_retry(max_tries = 5) %>%
      req_perform() %>% resp_body_xml() %>%
      xml_find_first("//IdList/Id") %>% xml_text()
    Sys.sleep(0.4)
    exp_xml <- request(paste0(eutils, "esummary.fcgi")) %>%
      req_url_query(db = "sra", id = uid) %>%
      req_retry(max_tries = 5) %>%
      req_perform() %>% resp_body_xml() %>%
      xml_find_first("//Item[@Name='ExpXml']") %>% xml_text()
    Sys.sleep(0.4)
    str_match(exp_xml, "<Biosample>([^<]+)</Biosample>")[, 2]
  })
}

# Fetch all attributes of the given BioSample accessions (long format)
fetch_biosamples <- function(accessions, batch_size = 100) {
  batches <- split(accessions, ceiling(seq_along(accessions) / batch_size))
  map_dfr(seq_along(batches), function(b) {
    cat(sprintf("  BioSample batch %d/%d\n", b, length(batches)))
    uids <- request(paste0(eutils, "esearch.fcgi")) %>%
      req_body_form(db = "biosample", retmax = "1000",
                    term = paste0(batches[[b]], "[accn]", collapse = " OR ")) %>%
      req_retry(max_tries = 5) %>%
      req_perform() %>% resp_body_xml() %>%
      xml_find_all("//IdList/Id") %>% xml_text()
    Sys.sleep(0.4)  # NCBI limit without API key: 3 requests/s
    doc <- request(paste0(eutils, "efetch.fcgi")) %>%
      req_body_form(db = "biosample", id = paste(uids, collapse = ",")) %>%
      req_retry(max_tries = 5) %>%
      req_perform() %>% resp_body_xml()
    Sys.sleep(0.4)
    map_dfr(xml_find_all(doc, "//BioSample"), function(s) {
      ids <- xml_text(xml_find_all(s, "./Ids/Id"))
      acc <- intersect(c(xml_attr(s, "accession"), ids), batches[[b]])[1]
      attrs <- xml_find_all(s, "./Attributes/Attribute")
      name <- coalesce(xml_attr(attrs, "harmonized_name"), xml_attr(attrs, "attribute_name"))
      bind_rows(
        tibble(Attribute = c("title", "organism"),
               Value = c(xml_text(xml_find_first(s, "./Description/Title")),
                         xml_attr(xml_find_first(s, "./Description/Organism"), "taxonomy_name"))),
        tibble(Attribute = name, Value = xml_text(attrs))
      ) %>% mutate(NCBI_biosample = acc, .before = 1)
    })
  })
}

if (!file.exists(file_biosample)) {
  cat("Downloading BioSample attributes from NCBI...\n")
  write_csv(fetch_biosamples(unique(na.omit(meta$NCBI_biosample))), file_biosample)
}
biosample_long <- read_csv(file_biosample, show_col_types = FALSE, col_types = cols(.default = "c"))
cat(sprintf("BioSample attributes for %d / %d genomes\n",
            sum(meta$NCBI_biosample %in% biosample_long$NCBI_biosample), nrow(meta)))

# ==============================================================================
# 2. Classify Isolation Source
# ==============================================================================
cat("=== Step 2: Classifying Isolation Source ===\n")

MISSING_VALUES <- "^(none|na|n/a|not applicable|not provided|not collected|missing|unknown|host|metagenome|-)$"
PAT_HUMAN <- "homo sapiens|human|408170"  # 408170 = NCBI taxid of "human gut metagenome"
PAT_ANIMAL <- paste0(
  "gallus|chicken|poultry|broiler|duck|goose|turkey|bird|avian|",
  "\\bbos\\b|bovine|cattle|\\bcow|rumen|ruminant|yak|sheep|ovis|goat|capra|deer|cervus|",
  "rangifer|reindeer|alces|moose|elk|buffalo|camel|artiodactyla|",
  "\\bpig\\b|swine|sus scrofa|porcine|horse|equus|equine|\\bass\\b|donkey|endurance ride|",
  "mouse|mice|murine|\\brat\\b|neotoma|myodes|rodent|rabbit|romerolagus|",
  "gorilla|\\bpan\\b|chimpanzee|bonobo|macaca|macaque|papio|baboon|presbytis|rhinopithecus|",
  "primate|monkey|koala|phascolarctos|marsupial|fish|kyphosus|frog|microhyla|",
  "termite|glyptotermes|epibolus|millipede|insect|invertebrate|coral|porites|animal")
PAT_ENV <- paste0(
  "water|lake|river|aquifer|\\bwell\\b|rifle|sediment|soil|landfill|leachate|sludge|",
  "bioreactor|digester|sewage|cave|microbial mat|marine|ocean|freshwater|spring|",
  "mine|stillage|effluent|biofilm|subsurface")
PAT_GENERIC <- "^(gut|feces|faeces|fecal|stool|intestin\\w*|digestive|host-associated)( metagenome| sample)?$"

# Source implied by a free-text field (NA if uninformative)
classify_text <- function(x) {
  x <- str_squish(tolower(x))
  x[is.na(x) | str_detect(x, MISSING_VALUES) | str_detect(x, PAT_GENERIC)] <- NA
  case_when(
    is.na(x) ~ NA_character_,
    str_detect(x, PAT_HUMAN) ~ "Human",
    str_detect(x, PAT_ANIMAL) ~ "Animal",
    str_detect(x, PAT_ENV) ~ "Environment",
    TRUE ~ NA_character_
  )
}

# Any non-human host counts as Animal
classify_host <- function(x) {
  x <- str_squish(tolower(x))
  x[is.na(x) | str_detect(x, MISSING_VALUES)] <- NA
  case_when(is.na(x) ~ NA_character_,
            str_detect(x, PAT_HUMAN) ~ "Human",
            TRUE ~ "Animal")
}

# One row per BioSample with the fields used for classification
SOURCE_FIELDS <- c(host = "host",
                   msrc = "metagenomic source", msrc2 = "metagenome_source", organism = "organism",
                   iso = "isolation_source",
                   ebs = "env_broad_scale", els = "env_local_scale", emed = "env_medium",
                   title = "title",
                   derived = "sample derived from", derived2 = "derived_from")

biosample_wide <- function(long) {
  long %>%
    filter(Attribute %in% SOURCE_FIELDS) %>%
    mutate(Field = names(SOURCE_FIELDS)[match(Attribute, SOURCE_FIELDS)]) %>%
    group_by(NCBI_biosample, Field) %>%
    summarise(Value = paste(unique(Value), collapse = "; "), .groups = "drop") %>%
    pivot_wider(names_from = Field, values_from = Value) %>%
    bind_rows(tibble(!!!setNames(rep(list(character()), length(SOURCE_FIELDS)), names(SOURCE_FIELDS)))) %>%
    filter(!is.na(NCBI_biosample))
}

classify_biosamples <- function(wide, gtdb_source = NA_character_) {
  wide %>%
    mutate(
      gtdb_source = gtdb_source,
      # "organism" of a metagenome sample is e.g. "chicken gut metagenome"
      msrc_all = paste(coalesce(msrc, ""), coalesce(msrc2, ""),
                       if_else(str_detect(coalesce(organism, ""), "metagenome$"), organism, "")) %>%
        str_squish() %>% na_if(""),
      by_host = classify_host(host),
      by_msrc = coalesce(classify_text(msrc), classify_text(msrc2), classify_text(msrc_all)),
      by_iso = classify_text(iso),
      by_gtdb = classify_text(gtdb_source),
      by_env = coalesce(classify_text(emed), classify_text(els), classify_text(ebs)),
      Source = coalesce(by_host, by_msrc, by_iso, by_gtdb, by_env),
      Basis = case_when(
        !is.na(by_host) ~ "BioSample host",
        !is.na(by_msrc) ~ "BioSample metagenome source",
        !is.na(by_iso) ~ "BioSample isolation source",
        !is.na(by_gtdb) ~ "GTDB isolation source",
        !is.na(by_env) ~ "BioSample env_*",
        TRUE ~ NA_character_),
      Source_Detail = case_when(
        !is.na(by_host) ~ host,
        !is.na(by_msrc) ~ msrc_all,
        !is.na(by_iso) ~ iso,
        !is.na(by_gtdb) ~ gtdb_source,
        !is.na(by_env) ~ coalesce(emed, els, ebs),
        TRUE ~ NA_character_)
    )
}

# Genomes not resolvable from NCBI metadata, assigned by BioProject description
BIOPROJECT_SOURCE <- tribble(
  ~NCBI_bioproject, ~Source,  ~Source_Detail,
  "PRJEB21624",     "Animal", "cattle rumen (BioProject PRJEB21624; Stewart et al. 2018)"
)

# Level 1: the genome's own BioSample
classify_genomes <- function(meta, long) {
  meta %>%
    select(Genome_accession, NCBI_biosample, NCBI_bioproject, NCBI_isolation_source) %>%
    left_join(biosample_wide(long), by = "NCBI_biosample") %>%
    { classify_biosamples(., gtdb_source = .$NCBI_isolation_source) }
}

# Parent BioSample accessions of unresolved genomes
parent_accessions <- function(genomes) {
  genomes %>%
    filter(is.na(Source)) %>%
    transmute(NCBI_biosample,
              Parent = str_extract_all(paste(derived, derived2), "SAM[NDE][A-Z]?\\d+"),
              SRA = str_extract_all(title, "[SED]R[RX]\\d+")) %>%
    unnest_longer(Parent, keep_empty = TRUE) %>%
    unnest_longer(SRA, keep_empty = TRUE)
}

genome_source <- classify_genomes(meta, biosample_long)
parents <- parent_accessions(genome_source)

# Download parent BioSamples (SRA accessions resolved to BioSamples first)
if (!"Parent_of" %in% names(biosample_long)) {
  sra_map <- parents %>% filter(!is.na(SRA)) %>% distinct(SRA) %>%
    mutate(Parent_SRA = sra_to_biosample(SRA))
  parents <- parents %>% left_join(sra_map, by = "SRA") %>%
    transmute(NCBI_biosample, Parent = coalesce(Parent, Parent_SRA)) %>%
    filter(!is.na(Parent)) %>% distinct()
  cat(sprintf("Downloading %d parent BioSamples of %d unresolved genomes...\n",
              n_distinct(parents$Parent), n_distinct(parents$NCBI_biosample)))
  parent_long <- fetch_biosamples(unique(parents$Parent)) %>%
    rename(Parent = NCBI_biosample) %>%
    inner_join(parents, by = "Parent", relationship = "many-to-many") %>%
    rename(Parent_of = NCBI_biosample, NCBI_biosample = Parent)
  biosample_long <- bind_rows(biosample_long %>% mutate(Parent_of = NA_character_), parent_long)
  write_csv(biosample_long, file_biosample)
}

# Level 2: parent samples (assigned only if all parents agree)
parent_source <- biosample_long %>%
  filter(!is.na(Parent_of)) %>%
  select(-Parent_of) %>% distinct() %>%
  biosample_wide() %>%
  classify_biosamples() %>%
  select(Parent = NCBI_biosample, Source, Source_Detail) %>%
  inner_join(biosample_long %>% filter(!is.na(Parent_of)) %>% distinct(Parent = NCBI_biosample, Parent_of),
             by = "Parent") %>%
  group_by(NCBI_biosample = Parent_of) %>%
  summarise(Parent_Source = if (n_distinct(Source) == 1) first(Source) else NA_character_,
            Parent_Detail = paste(unique(na.omit(Source_Detail)), collapse = "; "),
            Parents = paste(Parent, collapse = ","), .groups = "drop")

genome_source <- biosample_long %>%
  filter(is.na(Parent_of)) %>%
  classify_genomes(meta, .) %>%
  left_join(parent_source, by = "NCBI_biosample") %>%
  left_join(BIOPROJECT_SOURCE %>% rename(Project_Source = Source, Project_Detail = Source_Detail),
            by = "NCBI_bioproject") %>%
  mutate(
    Basis = case_when(!is.na(Source) ~ Basis,
                      !is.na(Parent_Source) ~ paste0("Parent BioSample (", Parents, ")"),
                      !is.na(Project_Source) ~ "BioProject description",
                      TRUE ~ "Unresolved"),
    Source_Detail = case_when(!is.na(Source) ~ Source_Detail,
                              !is.na(Parent_Source) ~ Parent_Detail,
                              !is.na(Project_Source) ~ Project_Detail),
    Source = coalesce(Source, Parent_Source, Project_Source, "Unknown")
  )

# Coarse host group of animal-derived genomes (descriptive only)
genome_source <- genome_source %>%
  mutate(
    d = tolower(Source_Detail),
    Animal_Group = case_when(
      Source != "Animal" ~ NA_character_,
      str_detect(d, "gallus|chicken|poultry|broiler|duck|goose|turkey|bird|avian|avi") ~ "Poultry",
      str_detect(d, paste0("\\bbos\\b|bovine|cattle|\\bcow|rumen|ruminant|yak|sheep|ovis|goat|capra|deer|cervus|",
                           "rangifer|alces|moose|elk|buffalo|camel|artiodactyla")) ~ "Ruminant / camelid",
      str_detect(d, "\\bpig\\b|swine|sus scrofa|porcine") ~ "Pig",
      str_detect(d, "horse|equus|equine|\\bass\\b|donkey|endurance ride") ~ "Equid",
      str_detect(d, "mouse|mice|murine|\\brat\\b|neotoma|myodes|microtus|vole|rodent|rabbit|romerolagus") ~ "Rodent / lagomorph",
      str_detect(d, "gorilla|\\bpan\\b|chimpanzee|bonobo|macaca|macaque|papio|baboon|presbytis|rhinopithecus|primate|monkey") ~ "Non-human primate",
      str_detect(d, "termite|glyptotermes|epibolus|millipede|insect|invertebrate|coral|porites") ~ "Invertebrate",
      TRUE ~ "Other vertebrate"
    )
  ) %>%
  select(-d)

source_table <- meta %>%
  select(Genome_accession, Family, Genus, Species, Completeness, Contamination,
         NCBI_biosample, NCBI_bioproject, NCBI_country) %>%
  left_join(genome_source %>% select(Genome_accession, Source, Animal_Group, Basis, Source_Detail,
                                     GTDB_Isolation_Source = NCBI_isolation_source),
            by = "Genome_accession") %>%
  arrange(factor(Source, levels = c("Human", "Animal", "Environment", "Unknown")), Family, Genus)

write_csv(source_table, "results/tables/Supplementary_Table_Isolation_Source.csv")

# Add the isolation source to Supplementary Table 18 (all Vampirovibrionia
# genomes, written by FigS10_vampirovibrionia.R)
file_supp_table_18 <- "results/tables/Supplementary_Table18_Vampirovibrionia_Genomes.csv"
stopifnot(file.exists(file_supp_table_18))
read_csv(file_supp_table_18, show_col_types = FALSE) %>%
  select(-any_of(c("Source", "Animal_Group", "Source_Basis", "Source_Detail"))) %>%
  left_join(source_table %>%
              select(Genome_accession, Source, Animal_Group, Source_Basis = Basis, Source_Detail),
            by = "Genome_accession") %>%
  write_csv(file_supp_table_18)

print(count(source_table, Source))
print(count(source_table, Source, Basis))
print(count(source_table, Animal_Group))

# ==============================================================================
# 3. KO Comparison by Source
# ==============================================================================
cat("=== Step 3: KO Statistics ===\n")

ko_matrix <- fread(file_ko_matrix) %>% as.data.frame()
genome_col <- colnames(ko_matrix)[1]

source_known <- source_table %>% filter(Source != "Unknown")
ko_mat <- ko_matrix %>%
  filter(.data[[genome_col]] %in% source_known$Genome_accession) %>%
  column_to_rownames(genome_col) %>%
  as.matrix()
ko_mat <- +(ko_mat > 0)
ko_mat <- ko_mat[, colSums(ko_mat) > 0, drop = FALSE]
source_known <- source_known %>% slice(match(rownames(ko_mat), Genome_accession))
stopifnot(identical(source_known$Genome_accession, rownames(ko_mat)))

ko_names <- tryCatch({
  x <- kegg_list_ko()
  tibble(KO_ID = sub("ko:", "", names(x)), KO_Name = unname(x))
}, error = function(e) tibble(KO_ID = character(), KO_Name = character()))

# Fisher's exact test of KO presence between two genome sets; KOs present in
# <= MIN_PREV_TEST of both sets are not tested
compare_groups <- function(mat, in_idx, out_idx) {
  a <- colSums(mat[in_idx, , drop = FALSE]);  n1 <- sum(in_idx)
  c <- colSums(mat[out_idx, , drop = FALSE]); n2 <- sum(out_idx)
  tested <- a / n1 > MIN_PREV_TEST | c / n2 > MIN_PREV_TEST
  p <- rep(NA_real_, length(a))
  p[tested] <- vapply(which(tested), function(i) {
    fisher.test(matrix(c(a[i], n1 - a[i], c[i], n2 - c[i]), nrow = 2, byrow = TRUE))$p.value
  }, numeric(1))
  tibble(
    KO_ID = colnames(mat),
    Prevalence_Human = a / n1,
    Prevalence_Comparator = c / n2,
    Difference = a / n1 - c / n2,
    P_value = p,
    FDR = p.adjust(p, method = "BH"),
    Category = case_when(
      FDR < SIG_FDR & Difference > SIG_DIFF ~ "Human-enriched",
      FDR < SIG_FDR & Difference < -SIG_DIFF ~ "Human-depleted",
      TRUE ~ "Not significant")
  )
}

CONTRASTS <- list(
  "Human vs Non-human" = c("Animal", "Environment"),
  "Human vs Animal" = "Animal",
  "Human vs Environment" = "Environment"
)

run_contrasts <- function(src, mat) {
  imap_dfr(CONTRASTS, function(comp, nm) {
    compare_groups(mat, src$Source == "Human", src$Source %in% comp) %>%
      mutate(Contrast = nm,
             N_Human = sum(src$Source == "Human"),
             N_Comparator = sum(src$Source %in% comp), .before = 1)
  }) %>%
    left_join(ko_names, by = "KO_ID") %>%
    relocate(KO_Name, .after = KO_ID)
}

stats_all <- run_contrasts(source_known, ko_mat) %>% mutate(Genome_Set = "All genomes", .before = 1)

hq <- source_known$Completeness > COMPLETENESS_CUTOFF
stats_hq <- run_contrasts(source_known[hq, ], ko_mat[hq, colSums(ko_mat[hq, ]) > 0, drop = FALSE]) %>%
  mutate(Genome_Set = "Completeness > 90%", .before = 1)

ko_stats <- bind_rows(stats_all, stats_hq) %>%
  mutate(Contrast = factor(Contrast, levels = names(CONTRASTS))) %>%
  arrange(Genome_Set, Contrast, FDR, desc(abs(Difference)))
write_csv(ko_stats, "results/tables/Supplementary_Table_Source_KO_Stats.csv")

ko_summary <- ko_stats %>%
  group_by(Genome_Set, Contrast) %>%
  summarise(N_Human = first(N_Human), N_Comparator = first(N_Comparator),
            N_KOs_Tested = sum(!is.na(P_value)),
            N_Human_Enriched = sum(Category == "Human-enriched"),
            N_Human_Depleted = sum(Category == "Human-depleted"), .groups = "drop")
print(ko_summary)

# ==============================================================================
# 4. KEGG Pathway Enrichment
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
  if (length(target_kos) == 0) return(tibble())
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

# Background: all KOs present in the compared genomes (as in 15_*.R)
enrich_res <- ko_stats %>%
  group_by(Genome_Set, Contrast) %>%
  group_modify(function(st, key) {
    map_dfr(c("Human-enriched", "Human-depleted"), function(ct) {
      run_enrichment(st$KO_ID[st$Category == ct], st$KO_ID) %>%
        mutate(KO_Set = ct, .before = 1)
    })
  }) %>%
  ungroup()
write_csv(enrich_res, "results/tables/Supplementary_Table_Gastranaerophilales_Source_KEGG_Enrichment.csv")

print(enrich_res %>% filter(p.adjust < 0.05) %>% count(Genome_Set, Contrast, KO_Set))

# ==============================================================================
# 5. Figure
# ==============================================================================
cat("=== Step 5: Figure ===\n")

source_colors <- c("Human" = "#D55E00", "Animal" = "#009E73", "Environment" = "#0072B2")
main_stats <- stats_all %>% filter(Contrast == "Human vs Non-human")

# (a) Number of genomes by source
p_a <- source_known %>%
  mutate(Source = factor(Source, levels = names(source_colors))) %>%
  count(Source) %>%
  ggplot(aes(Source, n, fill = Source)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), vjust = -0.4, size = 6 / .pt) +
  scale_fill_manual(values = source_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of genomes") +
  theme_nature()

# (b) PCoA of KO presence/absence (Jaccard)
pcoa <- cmdscale(vegdist(ko_mat, method = "jaccard", binary = TRUE), k = 2, eig = TRUE)
var_exp <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
p_b <- tibble(PCoA1 = pcoa$points[, 1], PCoA2 = pcoa$points[, 2],
              Source = factor(source_known$Source, levels = names(source_colors))) %>%
  arrange(desc(Source)) %>%
  ggplot(aes(PCoA1, PCoA2, color = Source)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(values = source_colors) +
  labs(x = sprintf("PCoA1 (%.1f%%)", var_exp[1]), y = sprintf("PCoA2 (%.1f%%)", var_exp[2]), color = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

# (c) Volcano plot, Human vs Non-human
p_c <- main_stats %>%
  filter(!is.na(FDR)) %>%
  ggplot(aes(Difference, -log10(FDR), color = Category)) +
  geom_hline(yintercept = -log10(SIG_FDR), linetype = "dashed", color = "gray60", linewidth = 0.2) +
  geom_vline(xintercept = c(-SIG_DIFF, SIG_DIFF), linetype = "dashed", color = "gray60", linewidth = 0.2) +
  geom_point(size = 0.5, alpha = 0.7) +
  ggrepel::geom_text_repel(data = ~ filter(.x, Category != "Not significant"),
                           aes(label = str_extract(KO_Name, "^[^;]+")), size = 6 / .pt,
                           max.overlaps = Inf, segment.size = 0.15, show.legend = FALSE) +
  scale_color_manual(values = c("Human-enriched" = "#D55E00", "Human-depleted" = "#0072B2",
                                "Not significant" = "#9CA3AF")) +
  labs(x = "Prevalence difference (Human \u2212 Non-human)", y = expression(-log[10]~FDR), color = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

# (d) Prevalence of the significant KOs by source
sig_kos <- main_stats %>% filter(Category != "Not significant") %>% arrange(Difference)
p_d <- as_tibble(ko_mat[, sig_kos$KO_ID, drop = FALSE]) %>%
  mutate(Source = source_known$Source) %>%
  pivot_longer(-Source, names_to = "KO_ID", values_to = "Present") %>%
  group_by(Source, KO_ID) %>%
  summarise(Prevalence = mean(Present), .groups = "drop") %>%
  left_join(sig_kos %>% select(KO_ID, KO_Name), by = "KO_ID") %>%
  mutate(Label = paste0(str_extract(KO_Name, "^[^;]+"), " (", KO_ID, ")"),
         Label = factor(Label, levels = unique(Label[match(sig_kos$KO_ID, KO_ID)])),
         Source = factor(Source, levels = rev(names(source_colors)))) %>%
  ggplot(aes(Prevalence * 100, Label, fill = Source)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = source_colors, breaks = names(source_colors)) +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Genomes with KO (%)", y = NULL, fill = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

p_combined <- (p_a + p_b + plot_layout(widths = c(1, 2))) / (p_c + p_d) +
  plot_layout(heights = c(1, 1.3)) +
  plot_annotation(tag_levels = "a") &
  supp_tag_theme

outfile <- "results/figures/Supplementary_Figure11_Source_Comparison"
save_supp_figure(p_combined, outfile, width = 180, height = 150)

cat("Done.\n")
