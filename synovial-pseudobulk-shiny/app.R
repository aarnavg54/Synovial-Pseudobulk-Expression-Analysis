# =============================================================================
# Pseudobulk Expression Analysis — Shiny App (synovial biopsy pseudobulk)
# Entry point. Run with:  shiny::runApp()
#
#   R/utils/    shared helper functions
#   R/ui/       theme/header + one file per tab
#   R/server/   shared state + one file per tab
#   www/        CSS and JavaScript
#   data/       bundled MSigDB catalogs (build with scripts/build_msigdb_catalogs.R)
# =============================================================================

source("R/utils/00_packages.R")
source("R/utils/01_core.R")
source("R/utils/02_data_prep.R")
source("R/utils/03_ml_helpers.R")
source("R/utils/04_gene_sets.R")
source("R/utils/05_differential_expression.R")
source("R/utils/06_plotting_and_colors.R")
source("R/utils/07_tables.R")
source("R/utils/08_export.R")
source("R/ui/theme_and_head.R")
source("R/ui/app_header.R")
source("R/ui/tab_01_data_setup.R")
source("R/ui/tab_02_visualization.R")
source("R/ui/tab_03_stats.R")
source("R/ui/tab_04_differential_expression.R")
source("R/ui/tab_05_pathway_enrichment.R")
source("R/ui/tab_06_gsva.R")
source("R/ui/tab_07_machine_learning.R")
source("R/ui/app_ui.R")
source("R/server/app_server.R")

shinyApp(ui, server)
