# SERVER module — Per-tab reset handlers (one modal/confirm pair per tab)
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

# ---------------------------------------------------------------------------
# SERVER — Tab reset handlers (one modal/confirm pair per tab)
# ---------------------------------------------------------------------------
observeEvent(input$universal_reset, {
  showModal(modalDialog(
    title = "🚨 Universal Reset",
    "This will completely wipe all uploaded data, clear plots, and delete statistical results. Are you sure you want to proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_universal_reset", "Yes, Reset Everything", class = "btn-danger")
    )
  ))
})
observeEvent(input$confirm_universal_reset, { session$reload() })

observeEvent(input$reset_setup, {
  showModal(modalDialog(
    title = "Reset Data Setup Tab",
    "This will wipe your current file uploads and column selections. Are you sure?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_setup", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_setup, { session$reload() })

observeEvent(input$reset_plots, {
  showModal(modalDialog(
    title = "Reset Visualization Tab",
    "This will clear your plot parameters, selected genes, and the generated graphs. Data Setup will remain locked. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_plots", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_plots, {
  removeModal()
  shinyjs::reset("normalize")
  updateSelectizeInput(session, "split_by", selected = character(0))
  shinyjs::reset("cell_types")
  updateSelectizeInput(session, "gene_input", selected = character(0))
  shinyjs::reset("gene_upload")
  viz_plot_cleared(TRUE)
})

observeEvent(input$reset_stats, {
  showModal(modalDialog(
    title = "Reset Statistical Tab",
    "This will clear your statistical parameters, target genes, and results table. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_stats", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_stats, {
  removeModal()
  shinyjs::reset("stats_normalize")
  shinyjs::reset("stats_celltype")
  updateSelectInput(session, "stats_split_by", selected = character(0))
  updateSelectInput(session, "choose_test", selected = "")
  shinyjs::reset("run_posthoc")
  shinyjs::reset("p_adjust_method")
  updateSelectizeInput(session, "stats_genes", selected = character(0))
  shinyjs::reset("stats_gene_upload")
  shinyjs::reset("p_cutoff")
  stats_results(NULL)
  stats_run_context(NULL)
  stats_plot_trigger(FALSE)
  shinyjs::hide("download_stats")
})

observeEvent(input$reset_ml, {
  showModal(modalDialog(
    title = "Reset Machine Learning Tab",
    "This will clear classifier parameters and results. Data Setup will remain locked. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_ml", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_ml, {
  removeModal()
  updateRadioButtons(session, "ml_comparison", selected = "two_group")
  updateSelectInput(session, "ml_model", selected = "logistic")
  updateSelectizeInput(session, "ml_genes", selected = character(0))
  updateSelectizeInput(session, "ml_covariates", selected = character(0))
  updateNumericInput(session, "ml_train_fraction", value = 0.7)
  updateNumericInput(session, "ml_threshold", value = 0.5)
  shinyjs::reset("ml_gene_upload")
  if (isTRUE(is_locked()) && nzchar(input$user_cell_col %||% "")) {
    updateSelectInput(session, "ml_group_col", selected = input$user_cell_col)
  }
})

observeEvent(input$reset_de, {
  showModal(modalDialog(
    title = "Reset Differential Expression Tab",
    "This will clear your DESeq2 parameters and results. Data Setup will remain locked. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_de", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_de, {
  removeModal()
  shinyjs::reset("de_celltype")
  shinyjs::reset("de_design_factor")
  shinyjs::reset("de_reference")
  shinyjs::reset("de_target")
  shinyjs::reset("de_use_pairing")
  shinyjs::reset("de_pair_factor")
  shinyjs::reset("de_p_adjust")
  shinyjs::reset("de_fdr")
  shinyjs::reset("de_lfc")
  shinyjs::reset("de_show_top")
  shinyjs::reset("de_top_n")
  updateSelectizeInput(session, "de_highlight", selected = character(0))
  de_results(NULL)
  shinyjs::hide("download_de")
})

observeEvent(input$reset_gsva, {
  showModal(modalDialog(
    title = "Reset GSVA Tab",
    "This will clear gene set selections, GSVA scores, and pathway plots. Data Setup will remain locked. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_gsva", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_gsva, {
  removeModal()
  shinyjs::reset("gsva_source")
  shinyjs::reset("gsva_collection")
  updateSelectizeInput(session, "gsva_db_sets", selected = character(0))
  shinyjs::reset("gsva_gene_sets_upload")
  custom_gene_sets(list())
  custom_gene_set_files(list())
  msigdb_catalog(NULL)
  shinyjs::reset("gsva_method")
  shinyjs::reset("gsva_count_type")
  shinyjs::reset("gsva_min_size")
  shinyjs::reset("gsva_max_size")
  shinyjs::reset("gsva_kcdf")
  shinyjs::reset("gsva_tau")
  shinyjs::reset("gsva_max_diff")
  shinyjs::reset("gsva_alpha")
  shinyjs::reset("gsva_ssgsea_norm")
  updateSelectizeInput(session, "gsva_split_by", selected = character(0))
  shinyjs::reset("gsva_cell_types")
  updateSelectizeInput(session, "gsva_plot_sets", selected = character(0), choices = character(0))
  gsva_results(NULL)
  gsva_plot_trigger(FALSE)
  gsva_plot_data(NULL)
  gsva_skipped_msg(NULL)
  shinyjs::hide("download_gsva")
})

observeEvent(input$reset_enrich, {
  showModal(modalDialog(
    title = "Reset Pathway Enrichment Tab",
    "This will clear enrichment parameters, results, and plots. Data Setup will remain locked. Proceed?",
    footer = tagList(
      modalButton("Cancel"),
      actionButton("confirm_reset_enrich", "Yes, Reset Tab", class = "btn-warning")
    )
  ))
})
observeEvent(input$confirm_reset_enrich, {
  removeModal()
  shinyjs::reset("enrich_source")
  shinyjs::reset("enrich_collection")
  shinyjs::reset("enrich_gene_sets_upload")
  enrich_custom_sets(list())
  enrich_catalog(NULL)
  shinyjs::reset("fgsea_rank_method")
  shinyjs::reset("fgsea_min_size")
  shinyjs::reset("fgsea_max_size")
  shinyjs::reset("cp_filter_mode")
  shinyjs::reset("cp_fdr")
  shinyjs::reset("cp_lfc")
  shinyjs::reset("cp_top_n")
  updateSelectInput(session, "enrich_plot_source", selected = "")
  shinyjs::reset("enrich_show_top")
  shinyjs::reset("enrich_top_n")
  updateSelectizeInput(session, "enrich_manual_pathways", choices = character(0), selected = character(0))
  shinyjs::reset("enrich_plot_type")
  shinyjs::reset("enrich_plot_x")
  shinyjs::reset("enrich_plot_color")
  fgsea_results(NULL)
  clusterprofiler_results(NULL)
  enrich_skipped_msg(NULL)
  enrich_plot_trigger(FALSE)
  shinyjs::hide("download_fgsea")
  shinyjs::hide("download_clusterprofiler")
})

observe({
  if (isTRUE(is_locked())) {
    shinyjs::enable("run_ml")
  } else {
    shinyjs::disable("run_ml")
  }
})
