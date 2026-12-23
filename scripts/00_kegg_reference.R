# ==============================================================================
# Script: 00_kegg_reference.R
# Description: Functions that read the local KEGG tables saved by
#              00_fetch_kegg_reference.R. Each returns the same named character vector as
#              the KEGGREST call noted next to it.
#              Usage: source("scripts/00_kegg_reference.R")
# Input: data/kegg/
# ==============================================================================

KEGG_DIR <- "data/kegg"

read_kegg_vector <- function(file) {
  path <- file.path(KEGG_DIR, file)
  if (!file.exists(path)) {
    stop(path, " not found. Run `Rscript scripts/00_fetch_kegg_reference.R` first.")
  }
  d <- read.delim(path, colClasses = "character", quote = "", comment.char = "",
                  na.strings = character())
  setNames(d$value, d$name)
}

# = KEGGREST::keggLink("pathway", "ko")  (names "ko:Kxxxxx", values "path:...")
kegg_link_ko_pathway <- function() read_kegg_vector("ko_pathway_link.tsv")

# = KEGGREST::keggList("pathway")
kegg_list_pathway <- function() read_kegg_vector("pathway_list.tsv")

# = KEGGREST::keggList("ko")
kegg_list_ko <- function() read_kegg_vector("ko_list.tsv")

# = KEGGREST::keggLink("ko", pathway_id), e.g. pathway_id = "path:map02040"
kegg_link_pathway_ko <- function(pathway_id) {
  link <- kegg_link_ko_pathway()
  kos <- names(link)[link == pathway_id]
  setNames(kos, rep(pathway_id, length(kos)))
}

# Release and retrieval date of the local tables (for Methods)
kegg_reference_info <- function() {
  readLines(file.path(KEGG_DIR, "retrieval_info.txt"))
}
