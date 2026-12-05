# SERVER module — App-wide: Download All Progress, RAM warning, Universal Reset
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

# ---------------------------------------------------------------------------
# SERVER — App-wide: Download All Progress + RAM warning + Universal Reset
# ---------------------------------------------------------------------------
output$download_all_progress <- downloadHandler(
  filename = function() paste0("Pseudobulk_Progress_", Sys.Date(), ".zip"),
  content = function(file) {
    ml_res <- tryCatch(ml_analysis(), error = function(e) NULL)
    has_tables <- !is.null(stats_results()) || !is.null(de_results()) || !is.null(gsva_results()) ||
      !is.null(fgsea_results()) || !is.null(clusterprofiler_results()) || !is.null(ml_res)
    has_plots <- length(export_plots()) > 0
    if (!has_tables && !has_plots) {
      showNotification(
        paste0(
          "Nothing to download yet. Run at least one analysis (Stats, Differential Expression, GSVA, ",
          "Pathways Enrichment, or Machine Learning) and generate plots, then try again."
        ),
        type = "warning", duration = 10
      )
      validate(need(
        FALSE,
        paste0(
          "No exportable results found. Complete an analysis tab and generate at least one plot ",
          "(e.g., Visualization, Stats, DE volcano, GSVA, Pathways Enrichment, or ML confusion matrix) ",
          "before using Download All Progress."
        )
      ))
    }
    zip_path <- build_progress_zip(
      stats_results(), de_results(), gsva_results(), fgsea_results(), clusterprofiler_results(),
      ml_res = ml_res, plots = export_plots()
    )
    validate(need(!is.null(zip_path) && file.exists(zip_path), "Could not build progress package."))
    file.copy(zip_path, file, overwrite = TRUE)
  }
)

observe({
  invalidateLater(30000, session)
  if (!isTRUE(is_locked())) return()
  total_mb <- get_process_memory_mb()
  if (total_mb >= 850 && !isTRUE(memory_warned())) {
    breakdown <- diagnose_memory_usage(
      isolate(dataset_data()),
      isolate(metadata_raw()),
      isolate(stats_results()),
      isolate(de_results()),
      isolate(gsva_results()),
      isolate(fgsea_results()),
      isolate(clusterprofiler_results()),
      tryCatch(isolate(ml_analysis()), error = function(e) NULL)
    )
    showNotification(
      format_memory_warning(total_mb, breakdown),
      type = "warning",
      duration = NULL
    )
    memory_warned(TRUE)
  }
})
