# Builds data/msigdb_catalogs.rds, the gene-set catalogs the app loads for the
# Pathways Enrichment and GSVA tabs (see load_bundled_msigdb_catalogs() in R/utils/04_gene_sets.R).
#
# Structure expected by the app: a named list, one element per collection label, each a
# data.frame with columns `gs_name` and `gene_symbol`:
#   "Hallmark", "GO: Biological Process", "GO: Molecular Function", "GO: Cellular Component"
#
# Usage (from the repository root):  Rscript scripts/build_msigdb_catalogs.R
# Requires the `msigdbr` package.

if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")

get_sets <- function(collection, subcollection = NULL) {
  # msigdbr >= 10 uses `collection`/`subcollection`; older versions use `category`/`subcategory`.
  df <- tryCatch(
    if (is.null(subcollection)) msigdbr::msigdbr(species = "Homo sapiens", collection = collection)
    else msigdbr::msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
    error = function(e) {
      old_sub <- if (is.null(subcollection)) NULL else sub("^GO:", "GO:", subcollection)
      if (is.null(old_sub)) msigdbr::msigdbr(species = "Homo sapiens", category = collection)
      else msigdbr::msigdbr(species = "Homo sapiens", category = collection, subcategory = old_sub)
    }
  )
  unique(as.data.frame(df[, c("gs_name", "gene_symbol")]))
}

catalogs <- list(
  "Hallmark"               = get_sets("H"),
  "GO: Biological Process" = get_sets("C5", "GO:BP"),
  "GO: Molecular Function" = get_sets("C5", "GO:MF"),
  "GO: Cellular Component" = get_sets("C5", "GO:CC")
)

dir.create("data", showWarnings = FALSE)
saveRDS(catalogs, "data/msigdb_catalogs.rds", compress = "xz")
for (nm in names(catalogs)) {
  cat(sprintf("%-24s %5d gene sets, %7d rows\n", nm, length(unique(catalogs[[nm]]$gs_name)), nrow(catalogs[[nm]])))
}
cat("Wrote data/msigdb_catalogs.rds\n")
