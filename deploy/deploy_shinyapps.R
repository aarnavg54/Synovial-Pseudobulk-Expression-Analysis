# Deploy to shinyapps.io with rsconnect.
#
# NEVER hard-code your account token/secret in a script or notebook that gets committed.
# Set them as environment variables (e.g. in ~/.Renviron, which is not part of this repo):
#   SHINYAPPS_NAME=<account name>
#   SHINYAPPS_TOKEN=<token>
#   SHINYAPPS_SECRET=<secret>
#
# Usage (from the repository root):  Rscript deploy/deploy_shinyapps.R

library(rsconnect)

stopifnot(
  nzchar(Sys.getenv("SHINYAPPS_NAME")),
  nzchar(Sys.getenv("SHINYAPPS_TOKEN")),
  nzchar(Sys.getenv("SHINYAPPS_SECRET"))
)
if (!file.exists("data/msigdb_catalogs.rds")) {
  stop("Run `Rscript scripts/build_msigdb_catalogs.R` first so the catalogs are bundled with the app.")
}

rsconnect::setAccountInfo(
  name   = Sys.getenv("SHINYAPPS_NAME"),
  token  = Sys.getenv("SHINYAPPS_TOKEN"),
  secret = Sys.getenv("SHINYAPPS_SECRET")
)

rsconnect::deployApp(
  appDir = ".",
  appFiles = c("app.R", "R", "www", "data"),
  appName = "synovial-pseudobulk-analysis",
  forceUpdate = TRUE
)
