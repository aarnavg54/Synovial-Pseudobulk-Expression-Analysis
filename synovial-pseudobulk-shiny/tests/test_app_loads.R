# Smoke test: every file parses, the app object builds, the whole server() function runs,
# and example data can be uploaded and locked.
# Usage (from the repository root):  Rscript tests/test_app_loads.R

suppressMessages(library(shiny))

files <- c("app.R", list.files("R", pattern = "\\.R$", recursive = TRUE, full.names = TRUE))
for (f in files) parse(f)
cat("OK  parsed", length(files), "R files\n")

app <- source("app.R")$value
stopifnot(inherits(app, "shiny.appobj"))
cat("OK  app object builds\n")

if (!file.exists("example_data/example_expression.csv")) source("scripts/generate_example_data.R")

testServer(app, {
  session$setInputs(analyze = 0)
  session$setInputs(
    dataset  = list(name = "expr.csv", datapath = normalizePath("example_data/example_expression.csv")),
    metadata = list(name = "meta.csv", datapath = normalizePath("example_data/example_metadata.csv")),
    user_bio_sample_col = "sample_id", user_cell_col = "cell_type"
  )
  session$setInputs(analyze = 1)
  stopifnot(isTRUE(is_locked()))
  stopifnot(nrow(dataset_data()) == 112, nrow(metadata_raw()) == 36)
})
cat("OK  server runs; example data uploads and locks\n")
