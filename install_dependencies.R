# Installs everything needed to run the app locally.
# Usage (from the repository root):  Rscript install_dependencies.R

cran_pkgs <- c(
  "shiny", "bslib", "shinyjs", "ggplot2", "dplyr", "tidyr", "plotly", "DT",
  "randomForest", "e1071", "class", "pROC",      # Machine Learning tab
  "msigdbr", "rsconnect"                         # building MSigDB catalogs / deploying
)
bioc_pkgs <- c("DESeq2", "GSVA", "fgsea", "clusterProfiler")

missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran)) install.packages(missing_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

cat("\nAll dependencies installed.\n")
cat("Next: Rscript scripts/build_msigdb_catalogs.R   (needed for Pathways Enrichment / GSVA database sets)\n")
cat("Then: shiny::runApp()\n")
