# ==============================================================================
# Script: 00_fetch_mgnify_annotation_coverage.R
# Author: Kotaro Murai
# Description: Download the eggNOG / InterPro annotation coverage of the UHGG
#              v2.0.2 species representatives from the MGnify API.
# Output: data/UHGG_species_rep_MGnify_annotation_coverage.csv
# ==============================================================================

library(httr2)
library(tidyverse)

out_file <- "data/UHGG_species_rep_MGnify_annotation_coverage.csv"

next_url <- paste0("https://www.ebi.ac.uk/metagenomics/api/v1/",
                   "genome-catalogues/human-gut-v2-0-2/genomes?format=json")

all_genomes <- list()
i <- 1

while (!is.null(next_url)) {
  cat("Page:", i, "\n")
  x <- request(next_url) %>%
    req_timeout(seconds = 120) %>%
    req_retry(max_tries = 5) %>%
    req_perform() %>%
    resp_body_json(simplifyVector = FALSE)

  all_genomes[[i]] <- map_dfr(x$data, function(z) {
    a <- z$attributes
    tibble(
      Genome = z$id,
      N_proteins = as.numeric(a[["num-proteins"]]),
      eggNOG_coverage = as.numeric(a[["eggnog-coverage"]]),
      InterPro_coverage = as.numeric(a[["ipr-coverage"]])
    )
  })

  # Follow API pagination
  next_url <- x$links$`next`
  i <- i + 1
  Sys.sleep(0.2)
}

coverage <- bind_rows(all_genomes)
write_csv(coverage, out_file)
cat(sprintf("Saved annotation coverage for %d genomes to %s\n", nrow(coverage), out_file))
