# SERVER module — Shared reactive values (lock, results caches, colors, memory)
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

# ---------------------------------------------------------------------------
# SERVER — Shared reactive values (lock, results caches, colors, memory)
# ---------------------------------------------------------------------------
shinyjs::addClass(selector = "body", class = "unlocked")
is_locked <- reactiveVal(FALSE)
metadata_locked <- reactiveVal(NULL)
lib_sizes_cache <- reactiveVal(NULL)

get_analysis_metadata <- function() {
  if (isTRUE(is_locked()) && !is.null(metadata_locked())) return(metadata_locked())
  metadata_raw()
}

all_available_genes <- reactiveVal(character())

# Visualization tab: a simple one-way "has the user generated a plot yet"
# flag, mirroring the eventReactive-based pattern used elsewhere in this
# app (and in the known-working reference app) instead of manually writing
# plot data into a separate pair of reactiveVals from inside an
# observeEvent. Using eventReactive means the data itself can never be
# "forgotten" the way viz_plot_data/viz_plot_trigger previously were.
viz_plot_cleared <- reactiveVal(TRUE)

stats_results <- reactiveVal(NULL)
stats_plot_trigger <- reactiveVal(FALSE)
stats_plot_data <- reactiveVal(NULL)

de_results <- reactiveVal(NULL)

gsva_results <- reactiveVal(NULL)
gsva_plot_trigger <- reactiveVal(FALSE)
gsva_plot_data <- reactiveVal(NULL)
custom_gene_sets <- reactiveVal(list())
msigdb_catalog <- reactiveVal(NULL)
gsva_skipped_msg <- reactiveVal(NULL)

fgsea_results <- reactiveVal(NULL)
clusterprofiler_results <- reactiveVal(NULL)
enrich_custom_sets <- reactiveVal(list())
enrich_catalog <- reactiveVal(NULL)
enrich_skipped_msg <- reactiveVal(NULL)
enrich_plot_trigger <- reactiveVal(FALSE)
ml_expression_genes <- reactiveVal(character())
custom_gene_set_files <- reactiveVal(list())
memory_warned <- reactiveVal(FALSE)
export_plots <- reactiveVal(list())
user_color_maps <- reactiveVal(list())
color_map_levels <- reactiveVal(character())
colors_locked <- reactiveVal(FALSE)
prev_color_column <- reactiveVal("")
color_ui_version <- reactiveVal(0)
stats_run_context <- reactiveVal(NULL)

# NOTE: isolate() is essential here. store_export_plot() is called from inside
# render functions; reading export_plots() without isolate() would make every
# render depend on the very value it writes, causing an endless re-render loop.
store_export_plot <- function(name, plot_obj) {
  if (is.null(plot_obj)) return(invisible(NULL))
  current <- isolate(export_plots())
  current[[name]] <- plot_obj
  export_plots(current)
  invisible(NULL)
}

get_synced_genes <- function() {
  unique(c(
    if (!is.null(input$gene_input)) input$gene_input else character(),
    if (!is.null(input$stats_genes)) input$stats_genes else character(),
    if (!is.null(input$de_highlight)) input$de_highlight else character(),
    if (!is.null(input$ml_genes)) input$ml_genes else character()
  ))
}

ml_error_box <- function(msg) {
  div(
    style = "background-color: #f8fafc; border-left: 4px solid #dc2626; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px;",
    tags$b(style = "color: #dc2626;", "Error: "),
    msg
  )
}
