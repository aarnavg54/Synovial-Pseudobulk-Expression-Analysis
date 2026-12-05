# Server entry point.
#
# The original app was a single ~3,400-line server() function whose tabs share state
# (locked data, DE results, color maps, ...). To keep that behaviour identical, each tab's
# logic lives in its own file and is sourced with local = TRUE *inside* server(), in the same
# order as the original code. Order matters only for shared definitions in 00-04.

server <- function(input, output, session) {
  source("R/server/00_shared_utilities.R", local = TRUE)
  source("R/server/01_shared_state.R", local = TRUE)
  source("R/server/02_global_actions.R", local = TRUE)
  source("R/server/03_tab_resets.R", local = TRUE)
  source("R/server/04_tab_gating.R", local = TRUE)
  source("R/server/05_data_setup.R", local = TRUE)
  source("R/server/06_gene_sync.R", local = TRUE)
  source("R/server/07_visualization.R", local = TRUE)
  source("R/server/08_stats.R", local = TRUE)
  source("R/server/09_machine_learning.R", local = TRUE)
  source("R/server/10_differential_expression.R", local = TRUE)
  source("R/server/11_gsva.R", local = TRUE)
  source("R/server/12_pathway_enrichment.R", local = TRUE)
}
