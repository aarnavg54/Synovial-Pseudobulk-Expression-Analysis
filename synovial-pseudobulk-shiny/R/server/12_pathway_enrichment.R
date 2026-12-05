# SERVER module — Tab: Pathways Enrichment
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: Pathways Enrichment  (SERVER)
# fgsea + clusterProfiler on DE results; enrichment plots & downloads
#############################################################################

get_enrichment_gene_sets <- function(min_size) {
  sets <- list()
  src <- input$enrich_source
  
  if (src %in% c("db", "both")) {
    catalog <- enrich_catalog()
    validate_notify(need(!is.null(catalog) && nrow(catalog) > 0,
                  "Select an MSigDB collection. All bundled pathways in that collection will be tested."))
    sets <- catalog_to_gene_sets(catalog)
  }
  
  if (src %in% c("custom", "both")) {
    custom_sets <- enrich_custom_sets()
    if (identical(src, "custom")) {
      validate_notify(need(length(custom_sets) > 0, "Upload at least one custom gene set file before running enrichment."))
    }
    sets <- c(sets, custom_sets)
  }
  
  validate_notify(need(length(sets) > 0, "No gene sets available. Choose an MSigDB collection and/or upload custom gene sets."))
  
  de_genes <- de_results()$df$Gene
  filter_info <- filter_gene_sets_for_dataset(sets, de_genes, min_size = min_size)
  
  skipped_msgs <- c()
  if (length(filter_info$skipped_empty) > 0) {
    skipped_msgs <- c(skipped_msgs, paste0(
      "Skipped ", length(filter_info$skipped_empty), " gene set(s) with no matching genes in the DE results: ",
      paste(head(filter_info$skipped_empty, 5), collapse = ", "),
      if (length(filter_info$skipped_empty) > 5) " ..." else ""
    ))
  }
  if (length(filter_info$skipped_small) > 0) {
    skipped_msgs <- c(skipped_msgs, paste0(
      "Skipped ", length(filter_info$skipped_small), " gene set(s) below the minimum size (", min_size, "): ",
      paste(head(filter_info$skipped_small, 5), collapse = ", "),
      if (length(filter_info$skipped_small) > 5) " ..." else ""
    ))
  }
  enrich_skipped_msg(if (length(skipped_msgs) > 0) skipped_msgs else NULL)
  
  validate_notify(need(length(filter_info$sets) > 0,
                paste0("No gene sets had at least ", min_size, " genes matching your DE result genes.")))
  
  filter_info$sets
}

get_clusterprofiler_genes <- function() {
  req(de_results())
  df <- de_results()$df
  
  genes <- switch(input$cp_filter_mode,
    threshold = {
      df$Gene[!is.na(df$padj) & !is.na(df$log2FoldChange) &
                df$padj <= input$cp_fdr & abs(df$log2FoldChange) >= input$cp_lfc]
    },
    top_up = {
      up <- df[!is.na(df$log2FoldChange) & df$log2FoldChange > 0, ]
      up <- up[order(up$padj, up$pvalue, na.last = TRUE), ]
      head(up$Gene, input$cp_top_n)
    },
    top_down = {
      down <- df[!is.na(df$log2FoldChange) & df$log2FoldChange < 0, ]
      down <- down[order(down$padj, down$pvalue, na.last = TRUE), ]
      head(down$Gene, input$cp_top_n)
    }
  )
  
  genes <- unique(genes[nzchar(genes)])
  validate_notify(need(length(genes) >= 5, "The selected gene list filter returned fewer than 5 genes. Adjust your thresholds or Top X value."))
  genes
}

output$enrich_de_status_msg <- renderUI({
  if (!is_locked()) {
    return(div(style = "background-color: #fff7ed; border-left: 4px solid #f59e0b; border-radius: 4px; padding: 10px; font-size: 13px; margin-bottom: 15px;",
               tags$b("Action needed: "), "Lock your data in Data Setup before running enrichment."))
  }
  if (is.null(de_results())) {
    return(div(style = "background-color: #fff7ed; border-left: 4px solid #f59e0b; border-radius: 4px; padding: 10px; font-size: 13px; margin-bottom: 15px;",
               tags$b("Action needed: "), "Run DESeq2 in the Differential Expression tab first. Enrichment uses that ranked gene list."))
  }
  bundle <- de_results()
  div(style = "background-color: #f0f9f8; border-left: 4px solid #4a8c82; border-radius: 4px; padding: 10px; font-size: 13px; margin-bottom: 15px;",
      tags$b("Using DE results: "), bundle$celltype, " | ", bundle$target, " vs ", bundle$reference,
      tags$br(), tags$span(style = "color: #64748b;",
                            "Pick an MSigDB collection to test all bundled pathways, then run fgsea and/or clusterProfiler."))
})

output$enrich_notice_ui <- renderUI({
  msgs <- enrich_skipped_msg()
  if (is.null(msgs) || length(msgs) == 0) return(NULL)
  
  div(style = "background-color: #fff7ed; border-left: 4px solid #f59e0b; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-bottom: 20px;",
      tags$b("Notice: "),
      tags$ul(lapply(msgs, tags$li))
  )
})

output$enrich_custom_sets_msg <- renderUI({
  sets <- enrich_custom_sets()
  if (length(sets) == 0) return(NULL)
  div(style = "background-color: #f0f9f8; border-radius: 6px; padding: 10px; font-size: 13px; color: #334155;",
      tags$b("Custom gene sets loaded: "), length(sets))
})

observeEvent(input$run_fgsea, {
  req(is_locked(), de_results())
  enrich_plot_trigger(FALSE)
  
  show_loading_modal("Running fgsea on ranked DE genes...")
  on.exit(stop_loading_modal(), add = TRUE)
  
  pathways <- get_enrichment_gene_sets(min_size = input$fgsea_min_size)
  stats <- build_de_rank_vector(de_results()$df, method = input$fgsea_rank_method)
  
  ensure_pkg("fgsea", bioc = TRUE)
  fgsea_res <- tryCatch({
    fgsea::fgsea(
      pathways = pathways,
      stats = stats,
      minSize = input$fgsea_min_size,
      maxSize = input$fgsea_max_size
    )
  }, error = function(e) {
    validate_notify(need(FALSE, paste("fgsea failed:", conditionMessage(e))))
  })
  
  fgsea_df <- as.data.frame(fgsea_res)
  if (nrow(fgsea_df) == 0) {
    validate_notify(need(FALSE, "fgsea returned no enriched pathways for the selected gene sets and ranking method."))
  }
  
  fgsea_df <- fgsea_df[order(fgsea_df$padj, fgsea_df$pval, na.last = TRUE), , drop = FALSE]
  fgsea_results(list(
    df = fgsea_df,
    rank_method = input$fgsea_rank_method
  ))
  
  shinyjs::show("download_fgsea")
  update_enrich_pathway_choices()
  showNotification(paste("fgsea completed with", nrow(fgsea_df), "pathway result(s)."), type = "message")
})

observeEvent(input$run_clusterprofiler, {
  req(is_locked(), de_results())
  enrich_plot_trigger(FALSE)
  
  show_loading_modal("Running clusterProfiler hypergeometric enrichment...")
  on.exit(stop_loading_modal(), add = TRUE)
  
  gene_sets <- get_enrichment_gene_sets(min_size = input$fgsea_min_size)
  genes <- get_clusterprofiler_genes()
  universe <- unique(de_results()$df$Gene)
  
  term2gene <- data.frame(
    term = rep(names(gene_sets), vapply(gene_sets, length, integer(1))),
    gene = unlist(gene_sets, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  
  ensure_pkg("clusterProfiler", bioc = TRUE)
  cp_res <- tryCatch({
    clusterProfiler::enricher(
      gene = genes,
      universe = universe,
      TERM2GENE = term2gene,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = input$fgsea_min_size,
      maxGSSize = input$fgsea_max_size
    )
  }, error = function(e) {
    validate_notify(need(FALSE, paste("clusterProfiler failed:", conditionMessage(e))))
  })
  
  cp_df <- as.data.frame(cp_res)
  if (nrow(cp_df) == 0) {
    validate_notify(need(FALSE, "clusterProfiler returned no enriched pathways for the selected gene list and gene sets."))
  }
  
  clusterprofiler_results(list(
    df = cp_df,
    genes_used = genes,
    filter_mode = input$cp_filter_mode
  ))
  
  shinyjs::show("download_clusterprofiler")
  update_enrich_pathway_choices()
  showNotification(paste("clusterProfiler completed with", nrow(cp_df), "pathway result(s)."), type = "message")
})

output$fgsea_table_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable fgsea.", style = "color: #94a3b8; font-style: italic;"))
  }
  if (is.null(de_results())) {
    return(div("Run DESeq2 in the Differential Expression tab first.", style = "color: #94a3b8; font-style: italic;"))
  }
  if (is.null(fgsea_results())) {
    return(div("Pick an MSigDB collection and click 'Run fgsea' to view results.", style = "color: #94a3b8; font-style: italic;"))
  }
  div(class = "plot-box", DTOutput("fgsea_table"))
})

output$fgsea_table <- renderDT({
  req(fgsea_results())
  display_df <- fgsea_results()$df
  if ("leadingEdge" %in% names(display_df)) {
    display_df$leadingEdge <- vapply(display_df$leadingEdge, function(x) {
      format_leading_edge_cell(x, n_show = 6)
    }, character(1))
  }
  datatable(display_df, rownames = FALSE, escape = FALSE,
            options = app_dt_options(),
            class = "display stripe hover compact") %>%
    formatRound(columns = intersect(c("pval", "padj", "ES", "NES", "log2err"), names(display_df)), digits = 5)
}, server = TRUE)

output$clusterprofiler_table_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable clusterProfiler.", style = "color: #94a3b8; font-style: italic;"))
  }
  if (is.null(de_results())) {
    return(div("Run DESeq2 in the Differential Expression tab first.", style = "color: #94a3b8; font-style: italic;"))
  }
  if (is.null(clusterprofiler_results())) {
    return(div("Pick an MSigDB collection and click 'Run clusterProfiler' to view results.", style = "color: #94a3b8; font-style: italic;"))
  }
  div(class = "plot-box", DTOutput("clusterprofiler_table"))
})

output$clusterprofiler_table <- renderDT({
  req(clusterprofiler_results())
  display_df <- clusterprofiler_results()$df
  if ("geneID" %in% names(display_df)) {
    display_df$geneID <- vapply(display_df$geneID, function(x) {
      format_leading_edge_cell(x, n_show = 6)
    }, character(1))
  }
  round_cols <- intersect(c("pvalue", "p.adjust", "qvalue"), names(display_df))
  dt <- datatable(display_df, rownames = FALSE, escape = FALSE,
                  options = app_dt_options(),
                  class = "display stripe hover compact")
  if (length(round_cols) > 0) {
    dt <- dt %>% formatRound(columns = round_cols, digits = 5)
  }
  dt
}, server = TRUE)

observeEvent(input$visualize_enrich, {
  req(input$enrich_plot_source)
  enrich_plot_trigger(TRUE)
})

select_enrichment_pathways_for_plot <- function(plot_df) {
  plot_df <- plot_df[order(plot_df$padj, plot_df$neg_log10_padj, na.last = TRUE), , drop = FALSE]
  
  top_paths <- character(0)
  if (isTRUE(input$enrich_show_top)) {
    top_n <- if (is.null(input$enrich_top_n)) 10L else as.integer(input$enrich_top_n)
    top_paths <- head(as.character(plot_df$pathway), top_n)
  }
  
  manual_paths <- if (is.null(input$enrich_manual_pathways)) character(0) else input$enrich_manual_pathways
  manual_paths <- intersect(manual_paths, as.character(plot_df$pathway))
  
  selected <- unique(c(top_paths, manual_paths))
  validate(need(length(selected) > 0,
                "Enable Top X significant pathways and/or select manual pathways from the results before plotting."))
  
  plot_df <- plot_df[as.character(plot_df$pathway) %in% selected, , drop = FALSE]
  plot_df <- plot_df[order(plot_df$padj, plot_df$neg_log10_padj, na.last = TRUE), , drop = FALSE]
  return(plot_df)
}

build_enrichment_plot_bundle <- function(source) {
  raw_df <- if (identical(source, "fgsea")) {
    req(fgsea_results())
    fgsea_results()$df
  } else {
    req(clusterprofiler_results())
    clusterprofiler_results()$df
  }
  
  plot_df <- prepare_enrichment_display(raw_df, analysis_type = source)
  plot_df <- select_enrichment_pathways_for_plot(plot_df)
  validate(need(nrow(plot_df) > 0, "No pathways available to plot."))
  
  plot_df$pathway <- factor(plot_df$pathway, levels = rev(as.character(plot_df$pathway)))
  
  x_col <- input$enrich_plot_x
  color_col <- input$enrich_plot_color
  if (x_col == "padj") {
    plot_df$plot_x <- plot_df$neg_log10_padj
    x_lab <- "-log10 Adjusted P-value"
  } else if (x_col == "qvalue") {
    if (!"neg_log10_qvalue" %in% names(plot_df)) {
      plot_df$neg_log10_qvalue <- -log10(pmax(plot_df$qvalue, .Machine$double.xmin))
    }
    plot_df$plot_x <- plot_df$neg_log10_qvalue
    x_lab <- "-log10 Q-value"
  } else if (x_col == "neg_log10_padj") {
    plot_df$plot_x <- plot_df$neg_log10_padj
    x_lab <- "-log10 Adjusted P-value"
  } else if (x_col == "NES" && (!"NES" %in% names(plot_df) || all(is.na(plot_df$NES)))) {
    plot_df$plot_x <- plot_df$neg_log10_padj
    x_lab <- "-log10 Adjusted P-value"
  } else {
    plot_df$plot_x <- plot_df[[x_col]]
    x_lab <- switch(x_col, NES = "Normalized Enrichment Score (NES)", size = "Gene Count", x_col)
  }
  
  if (color_col == "padj") {
    plot_df$plot_color <- plot_df$neg_log10_padj
    color_lab <- "-log10 Adjusted P-value"
  } else if (color_col == "qvalue") {
    if (!"neg_log10_qvalue" %in% names(plot_df)) {
      plot_df$neg_log10_qvalue <- -log10(pmax(plot_df$qvalue, .Machine$double.xmin))
    }
    plot_df$plot_color <- plot_df$neg_log10_qvalue
    color_lab <- "-log10 Q-value"
  } else if (color_col == "NES" && (!"NES" %in% names(plot_df) || all(is.na(plot_df$NES)))) {
    plot_df$plot_color <- plot_df$neg_log10_padj
    color_lab <- "-log10 Adjusted P-value"
  } else {
    plot_df$plot_color <- plot_df[[color_col]]
    color_lab <- switch(color_col, NES = "NES", size = "Gene Count", color_col)
  }
  
  plot_df$hover <- paste0(
    "<b>Pathway:</b> ", plot_df$pathway, "<br>",
    if ("NES" %in% names(plot_df) && !all(is.na(plot_df$NES))) paste0("<b>NES:</b> ", signif(plot_df$NES, 4), "<br>") else "",
    "<b>Adjusted P-value:</b> ", signif(plot_df$padj, 4), "<br>",
    "<b>Gene Count:</b> ", plot_df$size
  )
  
  list(data = plot_df, x_lab = x_lab, color_lab = color_lab, plot_type = input$enrich_plot_type, source = source)
}

make_enrichment_ggplotly <- function(bundle) {
  plot_df <- bundle$data
  left_margin <- max(180, min(420, 12 * nrow(plot_df)))
  plot_name <- paste0("pathways_enrichment_", bundle$source, "_", bundle$plot_type)
  
  p <- if (bundle$plot_type == "heatmap") {
    hm_long <- rbind(
      data.frame(Pathway = as.character(plot_df$pathway), Metric = "NES",
                 Value = if ("NES" %in% names(plot_df)) plot_df$NES else plot_df$plot_x,
                 stringsAsFactors = FALSE),
      data.frame(Pathway = as.character(plot_df$pathway), Metric = "-log10 Padj",
                 Value = plot_df$neg_log10_padj, stringsAsFactors = FALSE),
      data.frame(Pathway = as.character(plot_df$pathway), Metric = "Gene Count",
                 Value = plot_df$size, stringsAsFactors = FALSE)
    )
    hm_long$Pathway <- factor(hm_long$Pathway, levels = rev(as.character(plot_df$pathway)))
    hm_long$Metric <- factor(hm_long$Metric, levels = c("NES", "-log10 Padj", "Gene Count"))
    mid_val <- median(hm_long$Value, na.rm = TRUE)
    if (!is.finite(mid_val)) mid_val <- 0
    
    ggplot(hm_long, aes(Metric, Pathway, fill = Value)) +
      geom_tile(color = "white") +
      scale_fill_gradient2(low = "#0891b2", mid = "#f8fafc", high = "#4a8c82", midpoint = mid_val, name = "Value") +
      labs(x = NULL, y = NULL, title = "Pathway Enrichment Heatmap") +
      theme_minimal(base_size = 13) +
      theme(
        axis.text.y = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(size = 11, face = "bold"),
        panel.border = element_rect(color = "#cbd5e1", fill = NA),
        plot.title = element_text(face = "bold", color = "#4a8c82")
      )
  } else if (bundle$plot_type == "bubble") {
    ggplot(plot_df, aes(x = plot_x, y = pathway, size = size, color = plot_color, text = hover)) +
      geom_point(alpha = 0.85) +
      scale_size_continuous(name = "Gene Count", range = c(6, 18)) +
      scale_color_viridis_c(name = bundle$color_lab, option = "C") +
      labs(x = bundle$x_lab, y = NULL) +
      theme_minimal(base_size = 14) +
      theme(
        axis.text.y = element_text(size = 11, face = "bold"),
        panel.border = element_rect(color = "#cbd5e1", fill = NA)
      )
  } else {
    ggplot(plot_df, aes(x = plot_x, y = pathway, fill = plot_color, text = hover)) +
      geom_col(alpha = 0.9, width = 0.75) +
      scale_fill_viridis_c(name = bundle$color_lab, option = "C") +
      labs(x = bundle$x_lab, y = NULL) +
      theme_minimal(base_size = 14) +
      theme(
        axis.text.y = element_text(size = 11, face = "bold"),
        panel.border = element_rect(color = "#cbd5e1", fill = NA)
      )
  }
  
  store_export_plot(plot_name, p)
  ggplotly(p, tooltip = if (bundle$plot_type == "heatmap") "none" else "text") %>%
    layout(
      margin = list(t = 40, r = 50, b = 70, l = left_margin),
      autosize = TRUE,
      height = max(380, 34 * nrow(plot_df))
    ) %>%
    config(displaylogo = FALSE, modeBarButtonsToAdd = list("toImage"))
}

enrichment_plot_data <- reactive({
  req(enrich_plot_trigger(), input$enrich_plot_source)
  req(!identical(input$enrich_plot_source, "both"))
  input$enrich_show_top
  input$enrich_top_n
  input$enrich_manual_pathways
  build_enrichment_plot_bundle(input$enrich_plot_source)
})

output$enrich_plot_ui <- renderUI({
  if (!enrich_plot_trigger()) {
    return(div("Run enrichment, choose Top X and/or manual pathways, then click 'Generate Enrichment Plot'.",
               style = "color: #94a3b8; font-style: italic;"))
  }
  
  if (identical(input$enrich_plot_source, "both")) {
    return(tagList(
      h5("fgsea", style = "margin-top: 0; color: #334155; font-weight: 600;"),
      plotlyOutput("enrich_plotly_fgsea", height = "420px"),
      h5("clusterProfiler", style = "margin-top: 28px; color: #334155; font-weight: 600;"),
      plotlyOutput("enrich_plotly_cp", height = "420px")
    ))
  }
  
  height <- 450
  tryCatch({
    n_rows <- nrow(enrichment_plot_data()$data)
    plot_type <- input$enrich_plot_type
    height <- if (identical(plot_type, "heatmap")) {
      max(420, 42 * n_rows + 120)
    } else {
      max(400, 40 * n_rows)
    }
  }, error = function(e) NULL)
  
  plotlyOutput("enrich_plotly", height = paste0(height, "px"))
})

output$enrich_plotly <- renderPlotly({
  req(enrichment_plot_data())
  make_enrichment_ggplotly(enrichment_plot_data())
})

output$enrich_plotly_fgsea <- renderPlotly({
  req(enrich_plot_trigger(), identical(input$enrich_plot_source, "both"))
  input$enrich_show_top
  input$enrich_top_n
  input$enrich_manual_pathways
  make_enrichment_ggplotly(build_enrichment_plot_bundle("fgsea"))
})

output$enrich_plotly_cp <- renderPlotly({
  req(enrich_plot_trigger(), identical(input$enrich_plot_source, "both"))
  input$enrich_show_top
  input$enrich_top_n
  input$enrich_manual_pathways
  make_enrichment_ggplotly(build_enrichment_plot_bundle("clusterprofiler"))
})

output$download_fgsea <- downloadHandler(
  filename = function() {
    paste0("fgsea_Results_", Sys.Date(), ".csv")
  },
  content = function(file) {
    df <- fgsea_results()$df
    if ("leadingEdge" %in% names(df)) {
      df$leadingEdge <- vapply(df$leadingEdge, function(x) paste(x, collapse = ", "), character(1))
    }
    write.csv(df, file, row.names = FALSE)
  }
)

output$download_clusterprofiler <- downloadHandler(
  filename = function() {
    paste0("clusterProfiler_Results_", Sys.Date(), ".csv")
  },
  content = function(file) {
    write.csv(clusterprofiler_results()$df, file, row.names = FALSE)
  }
)
