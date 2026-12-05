# SERVER module — Tab: Visualization
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: Visualization  (SERVER)
# Build plot data on "Generate Plot"; render faceted box/jitter plots
#
# This follows the same eventReactive + "cleared" flag pattern used by a
# known-working reference implementation of this tab: the button click
# (a) flips a one-way flag off via observeEvent, and (b) separately drives
# an eventReactive that computes and returns the plot data directly.
# output$dynamic_plot_ui gates on that flag (falling back to a placeholder
# until the user has generated at least one plot), and output$viz_main_plot
# calls the eventReactive directly rather than reading a manually-managed
# reactiveVal.
#
# This also renders with plain renderPlot()/plotOutput() (ggplot2 only,
# no ggplotly() conversion), matching the reference app's rendering
# pipeline exactly. The Plotly-conversion layer that was here before is a
# known source of "blank/white box" symptoms: a dynamically-inserted
# plotlyOutput() can render its container without the widget inside ever
# initializing (e.g. if ggplotly() stumbles on the conditional
# geom_segment/geom_text significance-annotation layers). Dropping Plotly
# for this tab removes that whole failure mode.
#############################################################################
observeEvent(input$visualize, {
  req(is_locked())
  viz_plot_cleared(FALSE)
})

processed_plot_data <- eventReactive(input$visualize, {
  req(is_locked())
  
  show_loading_modal("Generating visualization...")
  on.exit({
    stop_loading_modal()
    free_memory()
  }, add = TRUE)
  
  df <- dataset_data()
  meta <- get_analysis_metadata()
  lib_sizes <- lib_sizes_cache()
  validate(need(!is.null(lib_sizes), "Library sizes are unavailable. Re-lock your data in Data Setup."))
  
  clean_dataset_names <- clean_colnames(colnames(df))
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  validate(need(!is.na(gene_col_index), "Could not find a Gene column in the expression dataset."))
  
  genes_to_plot <- input$gene_input[seq_len(min(15, length(input$gene_input)))]
  
  true_genes <- genes_to_plot[tolower(genes_to_plot) %in% tolower(df[[gene_col_index]])]
  meta_vars <- genes_to_plot[tolower(genes_to_plot) %in% tolower(colnames(meta))]
  
  # MEMORY FIX: Subset rows BEFORE renaming columns to avoid triggering a deep copy of the massive dataset
  gene_rows <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), , drop = FALSE]
  expr_df <- gene_rows[, -gene_col_index, drop = FALSE]
  colnames(expr_df) <- clean_dataset_names[-gene_col_index] # Assign clean names only to the tiny subset
  rm(gene_rows)
  
  if (isTRUE(input$normalize)) {
    expr_df <- cpm_normalize_expr(expr_df, lib_sizes)
    y_lab <- "Counts Per Million (CPM)"
  } else {
    expr_df[] <- lapply(expr_df, as.numeric)
    y_lab <- "Raw Expression Counts"
  }
  
  expr_df$Gene <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), gene_col_index]
  
  # MEMORY FIX: Destroy massive original dataset immediately, well before pivot_longer
  rm(df) 
  
  if (length(meta_vars) > 0) {
    meta_expr_list <- list()
    for (mv in meta_vars) {
      actual_mv <- colnames(meta)[tolower(colnames(meta)) == tolower(mv)][1]
      dummy_row <- data.frame(matrix(NA, nrow = 1, ncol = ncol(expr_df) - 1))
      colnames(dummy_row) <- colnames(expr_df)[colnames(expr_df) != "Gene"]
      for (rid in colnames(dummy_row)) {
        val <- meta[[actual_mv]][!is.na(meta$regex_id) & meta$regex_id == rid]
        if (length(val) > 0) dummy_row[1, rid] <- as.numeric(val[1])
      }
      dummy_row$Gene <- actual_mv
      meta_expr_list[[mv]] <- dummy_row
    }
    meta_expr_df <- do.call(rbind, meta_expr_list)
    expr_df <- bind_rows(expr_df, meta_expr_df)
    rm(meta_expr_df, meta_expr_list)
    if (length(true_genes) == 0) y_lab <- "Metadata Values"
  }
  plot_df <- pivot_longer(expr_df, cols = -Gene, names_to = "regex_id", values_to = "val")
  rm(expr_df)
  
  meta_keep <- unique(c(input$user_bio_sample_col, input$user_cell_col, input$split_by))
  plot_df <- merge(plot_df, slim_metadata(meta, meta_keep), by = "regex_id")
  rm(meta)
  
  plot_df <- plot_df[plot_df[[input$user_cell_col]] %in% input$cell_types, , drop = FALSE]
  
  validate(need(nrow(plot_df) > 0, 
    "Data Merge Failed: The system could not align the Sample IDs and Cell Types to the dataset headers."
  ))
  
  split_cols <- input$split_by
  if (length(split_cols) > 1) {
    plot_df$combined_split <- apply(plot_df[, split_cols, drop = FALSE], 1, paste, collapse = " | ")
  } else if (length(split_cols) == 1) {
    plot_df$combined_split <- plot_df[[split_cols]]
  } else {
    plot_df$combined_split <- "All"
  }
  plot_df$combined_split <- as.factor(plot_df$combined_split)
  plot_df[[input$user_cell_col]] <- factor(plot_df[[input$user_cell_col]])
  plot_df$Gene <- factor(plot_df$Gene, levels = genes_to_plot)
  
  list(data = plot_df, y_label = y_lab, genes = genes_to_plot)
})

output$dynamic_plot_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable visualization.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  }
  if (isTRUE(viz_plot_cleared()) || is.null(input$visualize) || input$visualize == 0) {
    return(div("Select parameters and click 'Generate Plot' to visualize.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  }
  res <- tryCatch(processed_plot_data(), error = function(e) NULL)
  genes <- if (!is.null(res)) res$genes else input$gene_input
  plot_height <- max(450, 320 * length(genes))
  div(
    class = "plot-box",
    plotOutput("viz_main_plot", height = paste0(plot_height, "px"))
  )
})
 
 output$viz_main_plot <- renderPlot({
  stats_results()
  stats_run_context()
  
  bundle <- processed_plot_data()
  plot_df <- bundle$data
  color_maps <- active_color_maps(user_color_maps())
  selected_pal <- resolve_plot_fill_colors(
    plot_df, input$split_by, "combined_split", color_maps
  )
  
  set.seed(42)
  p <- ggplot(plot_df, aes(x = !!sym(input$user_cell_col), y = val, fill = combined_split)) +
    geom_boxplot(
      outlier.shape = NA, outlier.color = NA, outlier.alpha = 0, alpha = 0.8,
      position = position_dodge(width = 0.75)
    ) +
    geom_jitter(
      aes(group = combined_split), color = "#334155", size = 1.2, alpha = 0.6,
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75)
    ) +
    facet_wrap(~Gene, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = selected_pal) +
    theme_bw(base_size = 14) +
    labs(x = "Cell Type", y = bundle$y_label, fill = "Group") +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      panel.border = element_rect(color = "#cbd5e1", fill = NA),
      strip.text = element_text(face = "bold", size = 13),
      legend.position = "top"
    )
  
  ctx <- stats_run_context()
  stats_res <- stats_results()
  if (!is.null(ctx) && !is.null(stats_res)) {
    ct_levels <- levels(plot_df[[input$user_cell_col]])
    sig_rows <- lapply(levels(plot_df$Gene), function(g) {
      gene_data <- plot_df[plot_df$Gene == g, , drop = FALSE]
      if (!should_annotate_viz_significance(
        g, input$split_by, gene_data, input$user_cell_col, stats_res, ctx
      )) {
        return(NULL)
      }
      ct_data <- gene_data[gene_data[[input$user_cell_col]] == ctx$celltype, , drop = FALSE]
      if (nrow(ct_data) == 0) return(NULL)
      ct_idx <- match(ctx$celltype, ct_levels)
      if (is.na(ct_idx)) return(NULL)
      max_y <- max(ct_data$val, na.rm = TRUE)
      min_y <- min(ct_data$val, na.rm = TRUE)
      y_range <- max(max_y - min_y, 1)
      y_bar <- max_y + (y_range * 0.08)
      y_star <- y_bar + (y_range * 0.02)
      data.frame(
        Gene = g,
        x = ct_idx,
        x_min = ct_idx - 0.35,
        x_max = ct_idx + 0.35,
        y_bar = y_bar,
        y_star = y_star,
        stringsAsFactors = FALSE
      )
    })
    sig_df <- do.call(rbind, sig_rows)
    if (!is.null(sig_df) && nrow(sig_df) > 0) {
      sig_df$Gene <- factor(sig_df$Gene, levels = levels(plot_df$Gene))
      p <- p +
        geom_segment(
          data = sig_df,
          aes(x = x_min, xend = x_max, y = y_bar, yend = y_bar),
          inherit.aes = FALSE,
          color = "#1e293b", linewidth = 0.6
        ) +
        geom_text(
          data = sig_df,
          aes(x = x, y = y_star, label = "*"),
          inherit.aes = FALSE,
          size = 6, color = "#1e293b", fontface = "bold"
        )
    }
  }
  
  store_export_plot("visualization", p)
  p
})
