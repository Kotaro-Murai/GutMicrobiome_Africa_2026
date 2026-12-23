# ==============================================================================
# Script: 00_fetch_kegg_reference.R
# Description: Download the KEGG tables used by the functional analyses and save
#              them with the KEGG release and retrieval date. The analysis scripts read
#              these files through 00_kegg_reference.R. Needs internet access to
#              rest.kegg.jp; re-running overwrites data/kegg/ with the current release.
# Output: data/kegg/ko_pathway_link.tsv  (keggLink("pathway", "ko"))
#         data/kegg/pathway_list.tsv     (keggList("pathway"))
#         data/kegg/ko_list.tsv          (keggList("ko"))
#         data/kegg/retrieval_info.txt   (date, KEGGREST version, KEGG release)
#         Each .tsv has two columns: name and value.
# ==============================================================================

library(KEGGREST)

kegg_dir <- "data/kegg"
dir.create(kegg_dir, showWarnings = FALSE, recursive = TRUE)

save_named_vector <- function(x, file) {
  stopifnot(length(x) > 0, !anyNA(names(x)))
  out <- data.frame(name = names(x), value = unname(x))
  write.table(out, file.path(kegg_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE)
  cat(sprintf("Saved %s (%d rows)\n", file, nrow(out)))
}

cat("Fetching KO-pathway links...\n")
save_named_vector(keggLink("pathway", "ko"), "ko_pathway_link.tsv")

cat("Fetching pathway names...\n")
save_named_vector(keggList("pathway"), "pathway_list.tsv")

cat("Fetching KO descriptions...\n")
save_named_vector(keggList("ko"), "ko_list.tsv")

writeLines(c(
  paste("Retrieved:", format(Sys.Date(), "%Y-%m-%d")),
  paste("KEGGREST version:", as.character(packageVersion("KEGGREST"))),
  "",
  "keggInfo(\"kegg\"):",
  keggInfo("kegg")
), file.path(kegg_dir, "retrieval_info.txt"))
cat("Saved retrieval_info.txt\n")
