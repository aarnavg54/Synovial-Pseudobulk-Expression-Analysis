# SERVER module — Tab: GSVA
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: GSVA  (SERVER)
# Score pathways, table, pathway activity plots, custom pathway export
#############################################################################

observeEvent(input$run_gsva, {
  req(is_locked())
  gsva_plot_trigger(FALSE)
  
  gene_sets <- selected_gsva_gene_sets()
  validate_notify(need(length(gene_sets) > 0, "Select or upload at least one gene set before running GSVA."))
  
  show_loading_modal("Running GSVA... This may take a minute for large gene set libraries.")
  on.exit({
    stop_loading_modal()
    free_memory()
  }, add = TRUE)
  
  df <- dataset_data()
  meta <- get_analysis_metadata()
  
  clean_dataset_names <- clean_colnames(colnames(df))
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  validate_notify(need(!is.na(gene_col_index), "Could not find a Gene column in the expression dataset."))
  
  gene_ids <- as.character(df[[gene_col_index]])
  colnames(df) <- clean_dataset_names
  
  matched_samples <- meta$regex_id[!is.na(meta$regex_id) & meta$regex_id %in% colnames(df)]
  validate_notify(need(length(matched_samples) > 0, "No metadata rows could be matched to expression columns."))
  
  expr_mat <- as.matrix(df[, matched_samples, drop = FALSE])
  mode(expr_mat) <- "numeric"
  rm(df)
  
  dup_genes <- duplicated(gene_ids)
  if (any(dup_genes)) {
    expr_mat <- expr_mat[!dup_genes, , drop = FALSE]
    gene_ids <- gene_ids[!dup_genes]
  }
  rownames(expr_mat) <- gene_ids
  rm(gene_ids)
  
  expr_mat[is.na(expr_mat)] <- 0
  
  if (identical(input$gsva_count_type, "log")) {
    expr_mat <- log2(expr_mat + 1)
  } else if (identical(input$gsva_count_type, "cpm")) {
    lib_sizes <- colSums(expr_mat, na.rm = TRUE)
    lib_sizes[lib_sizes == 0] <- 1
    expr_mat <- sweep(expr_mat, 2, lib_sizes, "/") * 1e6
  }
  
  dataset_genes <- rownames(expr_mat)
  filter_info <- filter_gene_sets_for_dataset(gene_sets, dataset_genes, min_size = input$gsva_min_size)
  filtered_sets <- filter_info$sets
  
  skipped_msgs <- c()
  if (length(filter_info$skipped_empty) > 0) {
    skipped_msgs <- c(skipped_msgs, paste0(
      "Skipped ", length(filter_info$skipped_empty), " gene set(s) with no matching genes in your dataset: ",
      paste(head(filter_info$skipped_empty, 5), collapse = ", "),
      if (length(filter_info$skipped_empty) > 5) " ..." else ""
    ))
  }
  if (length(filter_info$skipped_small) > 0) {
    skipped_msgs <- c(skipped_msgs, paste0(
      "Skipped ", length(filter_info$skipped_small), " gene set(s) below the minimum size (", input$gsva_min_size, "): ",
      paste(head(filter_info$skipped_small, 5), collapse = ", "),
      if (length(filter_info$skipped_small) > 5) " ..." else ""
    ))
  }
  gsva_skipped_msg(if (length(skipped_msgs) > 0) skipped_msgs else NULL)
  
  validate_notify(need(length(filtered_sets) > 0,
                paste0("No gene sets had at least ", input$gsva_min_size, " matching genes in your expression dataset.")))
  
  pathway_genes <- unique(unlist(filtered_sets, use.names = FALSE))
  expr_mat <- expr_mat[rownames(expr_mat) %in% pathway_genes, , drop = FALSE]
  validate_notify(need(nrow(expr_mat) > 0, "No expression genes overlap the selected pathways."))
  rm(pathway_genes, dataset_genes, filter_info)
  free_memory()
  
  ensure_pkg("GSVA", bioc = TRUE)
  gsva_param <- switch(input$gsva_method,
    gsva = GSVA::gsvaParam(
      exprData = expr_mat,
      geneSets = filtered_sets,
      minSize = input$gsva_min_size,
      maxSize = input$gsva_max_size,
      kcdf = input$gsva_kcdf,
      tau = input$gsva_tau,
      maxDiff = isTRUE(input$gsva_max_diff)
    ),
    ssgsea = GSVA::ssgseaParam(
      exprData = expr_mat,
      geneSets = filtered_sets,
      minSize = input$gsva_min_size,
      maxSize = input$gsva_max_size,
      alpha = input$gsva_alpha,
      normalize = isTRUE(input$gsva_ssgsea_norm)
    ),
    zscore = GSVA::zscoreParam(
      exprData = expr_mat,
      geneSets = filtered_sets,
      minSize = input$gsva_min_size,
      maxSize = input$gsva_max_size
    )
  )
  
  score_mat <- tryCatch(
    GSVA::gsva(gsva_param, verbose = FALSE),
    error = function(e) {
      validate_notify(need(FALSE, paste("GSVA failed:", conditionMessage(e))))
    }
  )
  
  score_df <- as.data.frame(score_mat, check.names = FALSE)
  score_df$Pathway <- rownames(score_mat)
  pathway_choices <- rownames(score_mat)
  rm(score_mat, expr_mat, gsva_param, filtered_sets, gene_sets)
  
  score_long <- pivot_longer(score_df, cols = -Pathway, names_to = "regex_id", values_to = "Score")
  rm(score_df)
  # Keep ALL metadata columns so the split-by selection can be changed after GSVA has run.
  score_long <- merge(score_long, slim_metadata(meta, colnames(meta)), by = "regex_id")
  rm(meta)
  
  gsva_results(list(
    long = score_long,
    method = input$gsva_method,
    y_label = paste0("GSVA Score (", toupper(input$gsva_method), ")")
  ))
  free_memory()
  default_plot_sets <- pathway_choices[seq_len(min(5, length(pathway_choices)))]
  updateSelectizeInput(session, "gsva_plot_sets", choices = pathway_choices, selected = default_plot_sets, server = TRUE)
  
  shinyjs::show("download_gsva")
  showNotification(paste("GSVA completed for", length(pathway_choices), "pathway(s)."), type = "message")
})

processed_gsva_plot_data <- eventReactive(input$visualize_gsva, {
  req(gsva_results())
  
  plot_sets <- input$gsva_plot_sets[seq_len(min(15, length(input$gsva_plot_sets)))]
  plot_df <- gsva_results()$long
  plot_df <- plot_df[plot_df$Pathway %in% plot_sets & plot_df[[input$user_cell_col]] %in% input$gsva_cell_types, , drop = FALSE]
  
  validate(need(nrow(plot_df) > 0, "No GSVA scores available for the selected pathways and cell types."))
  
  split_cols <- input$gsva_split_by
  if (length(split_cols) > 1) {
    plot_df$combined_split <- apply(plot_df[, split_cols, drop = FALSE], 1, paste, collapse = " | ")
  } else if (length(split_cols) == 1) {
    plot_df$combined_split <- plot_df[[split_cols]]
  } else {
    plot_df$combined_split <- "All"
  }
  plot_df$combined_split <- as.factor(plot_df$combined_split)
  plot_df$Pathway <- factor(plot_df$Pathway, levels = plot_sets)
  
  list(data = plot_df, y_label = gsva_results()$y_label, plot_sets = plot_sets)
})

observeEvent(input$visualize_gsva, {
  req(processed_gsva_plot_data())
  gsva_plot_trigger(TRUE)
  gsva_plot_data(processed_gsva_plot_data())
})

output$gsva_main_plot <- renderPlotly({
  req(gsva_plot_trigger(), gsva_plot_data())
  
  full_bundle <- gsva_plot_data()
  plot_df <- full_bundle$data
  selected_pal <- resolve_plot_fill_colors(
    plot_df, input$gsva_split_by, "combined_split",
    active_color_maps(user_color_maps())
  )
  
  set.seed(42)
  p <- ggplot(plot_df, aes(x = !!sym(input$user_cell_col), y = Score, fill = combined_split)) +
    geom_boxplot(
      outlier.shape = NA, outlier.color = NA, outlier.alpha = 0, alpha = 0.8,
      position = position_dodge(width = 0.75)
    ) +
    geom_jitter(
      aes(group = combined_split), color = "#334155", size = 1.2, alpha = 0.6,
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75)
    ) +
    facet_wrap(~Pathway, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = selected_pal) +
    theme_bw(base_size = 14) +
    labs(x = "Cell Type", y = full_bundle$y_label, fill = "Group") +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      panel.border = element_rect(color = "#cbd5e1", fill = NA),
      strip.text = element_text(face = "bold", size = 11)
    )
  
  store_export_plot("gsva_pathways", p)
  plt <- ggplotly(p, tooltip = c("x", "y", "fill")) %>%
    layout(boxmode = "group", margin = list(t = 60, r = 120, b = 80, l = 70)) %>%
    config(displaylogo = FALSE)
  
  for (i in seq_along(plt$x$data)) {
    if (identical(plt$x$data[[i]]$type, "box")) {
      plt$x$data[[i]]$marker <- list(opacity = 0)
    }
  }
  plt
})

output$gsva_custom_sets_msg <- renderUI({
  sets <- custom_gene_sets()
  files <- custom_gene_set_files()
  if (length(sets) == 0 && length(files) == 0) return(NULL)
  
  div(style = "background-color: #f0f9f8; border-radius: 6px; padding: 10px; font-size: 13px; color: #334155;",
      tags$b("Custom gene sets loaded: "), length(sets),
      if (length(files) > 0) tags$span(style = "color: #64748b;", paste0(" (from ", length(files), " stored file(s))")) else NULL)
})

output$gsva_skipped_ui <- renderUI({
  msgs <- gsva_skipped_msg()
  if (is.null(msgs) || length(msgs) == 0) return(NULL)
  
  div(style = "background-color: #fff7ed; border-left: 4px solid #f59e0b; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-bottom: 15px;",
      tags$b("Notice: "),
      tags$ul(lapply(msgs, tags$li))
  )
})

output$gsva_status_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable GSVA.", style = "color: #94a3b8; font-style: italic; margin-bottom: 15px;"))
  }
  if (is.null(gsva_results())) {
    return(tagList(
      div("Choose a gene set collection and pathways (or upload custom gene sets), then click 'Run GSVA'.", style = "color: #94a3b8; font-style: italic; margin-bottom: 15px;"),
      uiOutput("gsva_skipped_ui")
    ))
  }
  
  res <- gsva_results()
  # The result list only has `long` / `method` / `y_label` fields (there is no
  # `res$scores` matrix), so compute pathway/sample counts from the long data.
  n_pathways <- length(unique(res$long$Pathway))
  n_samples <- length(unique(res$long$regex_id))
  tagList(
    div(class = "summary-box",
        paste0(
          "GSVA complete using the ", toupper(res$method), " method for ",
          n_pathways, " pathway(s) across ", n_samples, " matched sample(s)."
        )),
    uiOutput("gsva_skipped_ui")
  )
})

output$gsva_table_ui <- renderUI({
  req(gsva_results())
  div(class = "plot-box", style = "margin-bottom: 25px;", DTOutput("gsva_scores_table"))
})

output$gsva_scores_table <- renderDT({
  req(gsva_results())
  display_df <- gsva_results()$long %>%
    dplyr::select(Pathway, regex_id, Score, all_of(unique(c(input$user_bio_sample_col, input$user_cell_col))))
  
  datatable(display_df, rownames = FALSE,
            options = app_dt_options(),
            class = "display stripe hover compact nowrap") %>%
    formatRound(columns = "Score", digits = 4)
}, server = TRUE)

output$dynamic_gsva_plot_ui <- renderUI({
  if (!gsva_plot_trigger()) {
    return(div("Run GSVA, pick pathways, then click 'Generate Pathway Plots'.", style = "color: #94a3b8; font-style: italic;"))
  }
  
  pathways <- gsva_plot_data()$plot_sets
  plot_height <- max(450, 320 * length(pathways))
  plotlyOutput("gsva_main_plot", height = paste0(plot_height, "px"))
})

output$download_gsva <- downloadHandler(
  filename = function() {
    paste0("GSVA_Scores_", Sys.Date(), ".csv")
  },
  content = function(file) {
    write.csv(gsva_results()$long, file, row.names = FALSE)
  }
)
