# SERVER module — Tab: Differential Expression
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: Differential Expression  (SERVER)
# Run DESeq2, volcano plot, results table, download
#############################################################################

observeEvent(input$run_de, {
  req(is_locked())
  
  show_loading_modal("Running DESeq2 Analysis... This process may take a few minutes for complex datasets.")
  on.exit({
    stop_loading_modal()
    free_memory()
  }, add = TRUE)
  
  ensure_pkg("DESeq2", bioc = TRUE)
  
  df <- dataset_data()
  meta <- metadata_raw()
  
  clean_dataset_names <- gsub("[^a-z0-9]", "", tolower(colnames(df)))
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  validate_notify(need(!is.na(gene_col_index), "Could not find a Gene column in the expression dataset."))
  
  gene_ids <- as.character(df[[gene_col_index]])
  colnames(df) <- clean_dataset_names
  
  clean_sample <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_bio_sample_col]]))
  clean_cell <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_cell_col]]))
  combo1 <- paste0(clean_sample, clean_cell)
  combo2 <- paste0(clean_cell, clean_sample)
  meta$regex_id <- ifelse(combo1 %in% clean_dataset_names, combo1,
                         ifelse(combo2 %in% clean_dataset_names, combo2, NA))
  meta_ct <- meta[trimws(as.character(meta[[input$user_cell_col]])) == input$de_celltype, , drop = FALSE]
  validate_notify(need(nrow(meta_ct) > 0, "No metadata rows were found for the selected cell type."))
  
  meta_ct <- meta_ct[!is.na(meta_ct$regex_id) & meta_ct$regex_id %in% colnames(df), , drop = FALSE]
  validate_notify(need(nrow(meta_ct) > 0, "No matched pseudobulk samples remain for this cell type."))
  
  group <- trimws(as.character(meta_ct[[input$de_design_factor]]))
  keep_groups <- !is.na(group) & nzchar(group) & group %in% c(input$de_reference, input$de_target)
  meta_ct <- meta_ct[keep_groups, , drop = FALSE]
  group <- group[keep_groups]
  
  validate_notify(need(length(unique(group)) == 2, "The selected cell type must contain both comparison groups."))
  
  pair_eval <- evaluate_de_pairing(
    meta_ct, group, input$de_reference, input$de_target,
    input$de_use_pairing, input$de_pair_factor, input$de_design_factor
  )
  validate_notify(need(pair_eval$ok, pair_eval$error))
  if (length(pair_eval$warnings) > 0) {
    for (msg in pair_eval$warnings) {
      showNotification(msg, type = "warning", duration = 8)
    }
  }
  
  meta_ct <- meta_ct[pair_eval$keep_idx, , drop = FALSE]
  group <- group[pair_eval$keep_idx]
  
  group_counts <- table(group)
  validate_notify(need(all(group_counts[c(input$de_reference, input$de_target)] >= 2), 
    "DESeq2 requires at least two matched pseudobulk replicates in each selected group."))
    
  sample_ids <- meta_ct$regex_id
  counts_matrix <- as.matrix(df[, sample_ids, drop = FALSE])
  mode(counts_matrix) <- "numeric"
  rm(df)
  
  dup_genes <- duplicated(gene_ids)
  if (any(dup_genes)) {
    showNotification(
      paste0("Removed ", sum(dup_genes), " duplicate gene name(s) (kept first occurrence)."),
      type = "warning", duration = 6
    )
    counts_matrix <- counts_matrix[!dup_genes, , drop = FALSE]
    gene_ids <- gene_ids[!dup_genes]
  }
  rownames(counts_matrix) <- gene_ids
  
  counts_matrix[is.na(counts_matrix)] <- 0
  if (any(abs(counts_matrix - round(counts_matrix)) > 1e-8)) {
     counts_matrix <- round(counts_matrix)
  }
  storage.mode(counts_matrix) <- "integer"
  
  keep_genes <- rowSums(counts_matrix >= 10) >= min(group_counts[c(input$de_reference, input$de_target)])
  counts_matrix <- counts_matrix[keep_genes, , drop = FALSE]
  validate_notify(need(nrow(counts_matrix) > 0, "No genes passed filtering."))
  
  validate_notify(
    need(!anyNA(counts_matrix), "FATAL DATA ERROR: Your dataset contains NA or missing values."),
    need(all(is.finite(counts_matrix)), "FATAL DATA ERROR: Your dataset contains infinite values."),
    need(all(counts_matrix >= 0, na.rm = TRUE), "FATAL DATA ERROR: Your dataset contains negative values.")
  )
  
  col_data <- if (isTRUE(input$de_use_pairing)) {
    pair_vals <- trimws(as.character(meta_ct[[input$de_pair_factor]]))
    data.frame(
      row.names = meta_ct$regex_id,
      condition = factor(group, levels = c(input$de_reference, input$de_target)),
      pair = factor(pair_vals)
    )
  } else {
    data.frame(
      row.names = meta_ct$regex_id,
      condition = factor(group, levels = c(input$de_reference, input$de_target))
    )
  }
  
  rm(meta, meta_ct, gene_ids)
  free_memory()
  
  de_design <- if (isTRUE(input$de_use_pairing)) ~ pair + condition else ~ condition
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts_matrix, colData = col_data, design = de_design)
  rm(counts_matrix)
        
  dds <- tryCatch(
    DESeq2::DESeq(dds, quiet = TRUE, parallel = FALSE),
    error = function(e) {
      validate_notify(need(FALSE, paste("DESeq2 failed:", conditionMessage(e))))
    }
  )
        
  de_res <- DESeq2::results(dds, contrast = c("condition", input$de_target, input$de_reference), alpha = input$de_fdr)
  norm_counts <- DESeq2::counts(dds, normalized = TRUE)
  ref_mean <- rowMeans(norm_counts[, col_data$condition == input$de_reference, drop = FALSE])
  target_mean <- rowMeans(norm_counts[, col_data$condition == input$de_target, drop = FALSE])
  rm(dds, norm_counts, col_data)
  free_memory()
  
  result_df <- data.frame(
    Gene = rownames(de_res),
    Mean_Reference = unname(ref_mean[rownames(de_res)]),
    Mean_Target = unname(target_mean[rownames(de_res)]),
    baseMean = de_res$baseMean,
    log2FoldChange = de_res$log2FoldChange,
    lfcSE = de_res$lfcSE,
    stat = if("stat" %in% names(de_res)) de_res$stat else NA,
    pvalue = de_res$pvalue,
    padj = p.adjust(de_res$pvalue, method = input$de_p_adjust),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  rm(de_res, ref_mean, target_mean)
  
  result_df$Significant <- !is.na(result_df$padj) & result_df$padj <= input$de_fdr & !is.na(result_df$log2FoldChange) & abs(result_df$log2FoldChange) >= input$de_lfc
  result_df$Direction <- ifelse(result_df$Significant & result_df$log2FoldChange > 0, "Upregulated",
    ifelse(result_df$Significant & result_df$log2FoldChange < 0, "Downregulated", "Not significant"))
    
  result_df <- result_df[order(result_df$padj, result_df$pvalue, na.last = TRUE), , drop = FALSE]
  
  de_results(list(
    df = result_df, 
    reference = input$de_reference, 
    target = input$de_target, 
    celltype = input$de_celltype,
    adjustment = input$de_p_adjust,
    lfc_thresh = input$de_lfc,
    fdr_thresh = input$de_fdr
  ))
  
  shinyjs::show("download_de")
})

output$de_missing_genes_msg <- renderUI({
  req(de_results())
  highlight_input <- if (is.null(input$de_highlight)) character(0) else input$de_highlight
  missing_genes <- setdiff(highlight_input, de_results()$df$Gene)
  
  if(length(missing_genes) > 0) {
    div(style = "background-color: #f8fafc; border-left: 4px solid #4a8c82; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-bottom: 20px; box-shadow: 0 1px 3px rgba(0,0,0,0.05);", 
        tags$b(style = "color: #4a8c82;", "Notice: "), "The following highlighted genes were filtered out by DESeq2 due to low expression counts and are excluded from the plot: ", 
        tags$i(paste(missing_genes, collapse = ", ")))
  } else {
    NULL
  }
})

output$de_plot_ui <- renderUI({
  if (!is_locked()) return(div("Lock your data in Data Setup to enable DESeq2 analysis.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  if (is.null(de_results())) return(div("Configure parameters and click 'Run DE Analysis' to view the Volcano plot.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  
  div(class = "plot-box",
      plotlyOutput("de_volcano", height = "500px"),
      uiOutput("de_manual_legend")
  )
})

output$de_manual_legend <- renderUI({
  req(de_results())
  manual <- if (is.null(input$de_highlight)) character(0) else input$de_highlight
  manual <- intersect(manual, de_results()$df$Gene)
  if (length(manual) == 0) return(NULL)
  cols <- setNames(gene_highlight_palette(length(manual)), manual)
  div(
    class = "de-manual-legend",
    div(class = "de-manual-legend-title", "Manual genes"),
    div(
      class = "de-manual-legend-items",
      lapply(manual, function(g) {
        tags$span(
          class = "de-manual-legend-item",
          tags$span(class = "de-manual-swatch", style = paste0("background-color:", cols[[g]], ";")),
          g
        )
      })
    )
  )
})
output$de_volcano <- renderPlotly({
  req(de_results())
  input$de_fdr
  input$de_lfc
  input$de_p_adjust
  input$de_show_top
  input$de_top_n
  input$de_highlight
  
  bundle <- de_results()
  df <- prepare_de_display_df(
    bundle$df,
    fdr_thresh = input$de_fdr,
    lfc_thresh = input$de_lfc,
    padj_method = input$de_p_adjust
  )
  
  manual_highlight <- if (is.null(input$de_highlight)) character(0) else input$de_highlight
  manual_highlight <- intersect(manual_highlight, df$Gene)
  
  top_highlight <- character(0)
  if (isTRUE(input$de_show_top)) {
    sig <- df[df$Significant, , drop = FALSE]
    sig <- sig[order(sig$padj, sig$pvalue, na.last = TRUE), , drop = FALSE]
    top_highlight <- head(sig$Gene, input$de_top_n)
  }
  
  top_only <- setdiff(top_highlight, manual_highlight)
  manual_colors <- setNames(gene_highlight_palette(length(manual_highlight)), manual_highlight)
  
  df$PointType <- "Not significant"
  df$PointType[df$Direction == "Upregulated"] <- "Upregulated"
  df$PointType[df$Direction == "Downregulated"] <- "Downregulated"
  
  df$hover <- paste0(
    "<b>Gene:</b> ", df$Gene,
    "<br><b>Mean ", bundle$reference, ":</b> ", signif(df$Mean_Reference, 4),
    "<br><b>Mean ", bundle$target, ":</b> ", signif(df$Mean_Target, 4),
    "<br><b>log2FC (", bundle$target, " vs ", bundle$reference, "):</b> ", signif(df$log2FoldChange, 4),
    "<br><b>P-value:</b> ", signif(df$pvalue, 4),
    "<br><b>Adjusted p-value:</b> ", signif(df$padj, 4)
  )
  
  bg_df <- df[!df$Gene %in% c(top_only, manual_highlight), , drop = FALSE]
  base_colors <- c(
    "Upregulated" = "#ef4444",
    "Downregulated" = "#3b82f6",
    "Not significant" = "#cbd5e1"
  )
  
  p <- ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, text = hover)) +
    geom_point(
      data = bg_df,
      aes(color = PointType),
      alpha = 0.55, size = 1.6, na.rm = TRUE
    ) +
    scale_color_manual(values = base_colors)
  
  if (length(top_only) > 0) {
    top_df <- df[df$Gene %in% top_only, , drop = FALSE]
    p <- p + geom_point(
      data = top_df,
      aes(x = log2FoldChange, y = neg_log10_padj),
      inherit.aes = FALSE,
      alpha = 0.95, size = 3.4, stroke = 0.8, shape = 21,
      fill = "#4a8c82", color = "#1e293b"
    )
  }
  
  for (g in manual_highlight) {
    sub <- df[df$Gene == g, , drop = FALSE]
    if (nrow(sub) == 0) next
    col <- manual_colors[[g]]
    p <- p + geom_point(
      data = sub,
      aes(x = log2FoldChange, y = neg_log10_padj),
      inherit.aes = FALSE,
      alpha = 0.95, size = 3.4, stroke = 0.8, shape = 21,
      fill = col, color = "#1e293b"
    )
  }
  
  p <- p +
    geom_vline(xintercept = c(-input$de_lfc, input$de_lfc), linetype = "dashed", color = "#5b6b79") +
    geom_hline(yintercept = -log10(max(input$de_fdr, .Machine$double.xmin)), linetype = "dashed", color = "#5b6b79") +
    labs(
      x = paste0("log2 Fold Change (", bundle$target, " vs ", bundle$reference, ")"),
      y = paste0("-log10 Adjusted p-value (", input$de_p_adjust, ")"),
      color = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "top",
      axis.text = element_text(face = "bold"),
      panel.border = element_rect(color = "#cbd5e1", fill = NA)
    )
  
  store_export_plot("differential_expression_volcano", p)
  ggplotly(p, tooltip = "text") %>%
    layout(
      hovermode = "closest",
      margin = list(t = 60, r = 30, b = 60, l = 70),
      legend = list(orientation = "h", y = 1.12, x = 0.5, xanchor = "center")
    ) %>%
    config(displaylogo = FALSE)
})

output$de_table_ui <- renderUI({
  req(de_results())
  div(class = "plot-box", DTOutput("de_table"))
})
output$de_table <- renderDT({
  req(de_results())
  input$de_fdr
  input$de_lfc
  input$de_p_adjust
  display_df <- prepare_de_display_df(
    de_results()$df,
    fdr_thresh = input$de_fdr,
    lfc_thresh = input$de_lfc,
    padj_method = input$de_p_adjust
  )
  datatable(display_df, rownames = FALSE,
            options = app_dt_options(),
            class = "display stripe hover compact nowrap") %>%
    formatRound(columns = c('Mean_Reference', 'Mean_Target', 'baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj'), digits = 5)
}, server = TRUE)
output$download_de <- downloadHandler(
  filename = function() {
    paste0("DESeq2_", input$de_celltype, "_", input$de_target, "_vs_", input$de_reference, "_", Sys.Date(), ".csv")
  },
  content = function(file) {
    write.csv(de_results()$df, file, row.names = FALSE, na = "")
  }
)
