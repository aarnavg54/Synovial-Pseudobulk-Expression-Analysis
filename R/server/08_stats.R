# SERVER module — Tab: Stats
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: Stats  (SERVER)
# Run feature-wise tests, results table, significant-result plots
#############################################################################
output$ttest_alt_ui <- renderUI({
  req(input$choose_test == "ttest", input$stats_split_by, metadata_raw())
  groups <- unique(na.omit(metadata_raw()[[input$stats_split_by]]))
  if (length(groups) != 2) {
    return(selectInput("ttest_alternative", "Alternative Hypothesis:",
                       choices = c("Two-sided (any difference)" = "two.sided"), selected = "two.sided"))
  }
  # t.test() orders groups alphabetically (factor levels), and 'greater'/'less'
  # refer to the FIRST level relative to the second, so label accordingly.
  g_sorted <- sort(as.character(groups))
  g1 <- g_sorted[1]
  g2 <- g_sorted[2]
  alt_choices <- c("two.sided", "greater", "less")
  names(alt_choices) <- c(
    paste0("Two-sided (", g1, " vs ", g2, " — any difference)"),
    paste0("Greater in ", g1, " (mean ", g1, " > ", g2, ")"),
    paste0("Less in ", g1, " (mean ", g1, " < ", g2, ")")
  )
  selectInput("ttest_alternative", "Alternative Hypothesis:",
              choices = alt_choices,
              selected = "two.sided")
})

output$test_description <- renderUI({
  desc <- switch(input$choose_test,
    ttest = "t-test: Compares the means of exactly two groups.",
    mannw = "Mann-Whitney: A non-parametric alternative for comparing two independent groups when data are not normally distributed.",
    anova = "ANOVA (Analysis of Variance): Compares the means of three or more independent groups.",
    kruskal = "Kruskal-Wallis: A non-parametric alternative to ANOVA for three or more independent groups.",
    ""
  )
  if(desc != "") {
    div(class = "section-desc", style = "margin-top: 8px;", desc)
  } else { NULL }
})
observeEvent(input$run_stats_btn, {
  req(is_locked())
  validate_notify(need(input$choose_test != "", "Please select a valid Statistical Test."))
  
  stats_plot_trigger(FALSE) 
  show_loading_modal("Calculating feature-wise statistics across all selected items...")
  on.exit({
    stop_loading_modal()
    free_memory()
  }, add = TRUE)
  
  genes <- input$stats_genes
  validate_notify(need(length(genes) > 0, "Select at least one gene in the Target Features to Compare input."))
  
  df <- dataset_data()
  meta <- get_analysis_metadata()
  lib_sizes <- lib_sizes_cache()
  
  clean_dataset_names <- clean_colnames(colnames(df))
  colnames(df) <- clean_dataset_names
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  
  true_genes <- genes[tolower(genes) %in% tolower(df[[gene_col_index]])]
  meta_vars <- genes[tolower(genes) %in% tolower(colnames(meta))]
  
  gene_rows <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), , drop = FALSE]
  expr_df <- gene_rows[, -gene_col_index, drop = FALSE]
  rm(gene_rows)
  
  if (isTRUE(input$stats_normalize)) {
    validate_notify(need(!is.null(lib_sizes), "Library sizes are unavailable. Re-lock your data in Data Setup."))
    expr_df <- cpm_normalize_expr(expr_df, lib_sizes)
  } else {
    expr_df[] <- lapply(expr_df, as.numeric)
  }
  
  expr_df$Gene <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), gene_col_index]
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
  }
  plot_df <- pivot_longer(expr_df, cols = -Gene, names_to = "regex_id", values_to = "val")
  rm(expr_df)
  plot_df <- merge(
    plot_df,
    slim_metadata(meta, c(input$user_bio_sample_col, input$user_cell_col, input$stats_split_by)),
    by = "regex_id"
  )
  rm(meta)
  
  plot_df <- plot_df[plot_df[[input$user_cell_col]] == input$stats_celltype, , drop = FALSE]
  validate_notify(need(nrow(plot_df) > 0, "No data available for the selected cell type."))
  
  split_col <- input$stats_split_by
  ttest_alt <- input$ttest_alternative %||% "two.sided"
  
  rows <- lapply(genes, function(g) {
    gene_data <- plot_df %>% filter(Gene == g)
    df_test <- gene_data[!is.na(gene_data$val) & !is.na(gene_data[[split_col]]), ]
    
    groups <- as.factor(as.character(df_test[[split_col]]))
    n_groups <- nlevels(groups)
    df_test$Group <- groups
    
    p_val <- NA_real_
    error_msg <- NA_character_
    
    if(n_groups < 2) {
      error_msg <- "Not enough groups to compare"
    } else if(input$choose_test %in% c("ttest", "mannw") && n_groups != 2) {
      error_msg <- "Requires exactly 2 groups"
    } else if(input$choose_test %in% c("anova", "kruskal") && n_groups < 3) {
      error_msg <- "Requires 3+ groups"
    } else {
      f <- as.formula("val ~ Group")
      p_val <- tryCatch({
        if (input$choose_test == "ttest") {
          t.test(f, data = df_test, alternative = ttest_alt, var.equal = input$ttest_var_equal == "TRUE")$p.value
        } else if (input$choose_test == "mannw") {
          wilcox.test(f, data = df_test)$p.value
        } else if (input$choose_test == "anova") {
          summary(aov(f, data = df_test))[[1]][["Pr(>F)"]][1]
        } else {
          kruskal.test(f, data = df_test)$p.value
        }
      }, error = function(e) NA_real_)
    }
    
    test_name <- c(ttest = "t-test", mannw = "Mann-Whitney", anova = "ANOVA", kruskal = "Kruskal-Wallis")[[input$choose_test]]
    
    overall_row <- data.frame(
      Feature = g,
      Result_Type = "Overall",
      Test = test_name,
      Grouping_Column = split_col,
      Comparison = if(!is.na(error_msg)) error_msg else paste(levels(groups), collapse = " vs "),
      P_Value = p_val,
      Adjusted_P_Value = NA_real_,
      stringsAsFactors = FALSE
    )
    
    posthoc_rows <- NULL
    if (!is.na(p_val) && p_val <= input$p_cutoff && isTRUE(input$run_posthoc)) {
      if(input$choose_test == "anova") {
        posthoc_rows <- tryCatch({
          fit <- aov(f, data = df_test)
          tuk <- TukeyHSD(fit, "Group")$Group
          data.frame(
            Feature = g,
            Result_Type = "Post-hoc",
            Test = "Tukey HSD",
            Grouping_Column = split_col,
            Comparison = gsub("-", " vs ", rownames(tuk), fixed = TRUE),
            P_Value = NA_real_,
            Adjusted_P_Value = tuk[, "p adj"],
            stringsAsFactors = FALSE
          )
        }, error = function(e) NULL)
      } else if (input$choose_test == "kruskal") {
        posthoc_rows <- tryCatch({
          pw <- pairwise.wilcox.test(df_test$val, df_test$Group, p.adjust.method = "BH")$p.value
          comparisons <- which(!is.na(pw), arr.ind = TRUE)
          if (nrow(comparisons) > 0) {
            comp_names <- paste(rownames(pw)[comparisons[, 1]], "vs", colnames(pw)[comparisons[, 2]])
            adj_vals <- pw[comparisons]
            data.frame(
              Feature = g,
              Result_Type = "Post-hoc",
              Test = "Pairwise Wilcoxon BH",
              Grouping_Column = split_col,
              Comparison = comp_names,
              P_Value = NA_real_,
              Adjusted_P_Value = adj_vals,
              stringsAsFactors = FALSE
            )
          } else NULL
        }, error = function(e) NULL)
      }
    }
    
    if (is.null(posthoc_rows)) overall_row else rbind(overall_row, posthoc_rows)
  })
  
  final_results <- do.call(rbind, rows)
  
  if (input$p_adjust_method != "none" && nrow(final_results) > 0) {
    overall_mask <- final_results$Result_Type == "Overall"
    final_results$Adjusted_P_Value[overall_mask] <- p.adjust(final_results$P_Value[overall_mask], method = input$p_adjust_method)
  }
  
  final_results$Significant <- ifelse(!is.na(final_results$Adjusted_P_Value) & final_results$Adjusted_P_Value <= input$p_cutoff, "Yes", 
                               ifelse(!is.na(final_results$P_Value) & is.na(final_results$Adjusted_P_Value) & final_results$P_Value <= input$p_cutoff, "Yes", "No"))
  
  num_cols <- sapply(final_results, is.numeric)
  final_results[num_cols] <- lapply(final_results[num_cols], function(x) {
      x[is.infinite(x) | is.nan(x)] <- NA
      signif(x, digits = 5) 
  })
  
  stats_results(final_results)
  stats_run_context(list(
    celltype = input$stats_celltype,
    split_col = input$stats_split_by,
    p_cutoff = input$p_cutoff
  ))
  shinyjs::show("download_stats")
})

# Generation Logic for the Significant Statistics Plots
observeEvent(input$visualize_stats, {
  on.exit(free_memory(), add = TRUE)
  req(stats_results())
  
  sig_genes <- stats_results() %>%
    filter(Significant == "Yes" & Result_Type == "Overall") %>%
    pull(Feature) %>%
    unique()
  
  if (length(sig_genes) == 0) {
    showNotification("No significant features found to visualize.", type = "warning")
    return()
  }
  if (length(sig_genes) > 15) {
    showNotification("Visualizing top 15 significant features to maintain performance.", type = "message")
    sig_genes <- sig_genes[1:15]
  }
  
  df <- dataset_data()
  meta <- get_analysis_metadata()
  lib_sizes <- lib_sizes_cache()
  
  clean_dataset_names <- clean_colnames(colnames(df))
  colnames(df) <- clean_dataset_names
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  
  true_genes <- sig_genes[tolower(sig_genes) %in% tolower(df[[gene_col_index]])]
  meta_vars <- sig_genes[tolower(sig_genes) %in% tolower(colnames(meta))]
  
  gene_rows <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), , drop = FALSE]
  expr_df <- gene_rows[, -gene_col_index, drop = FALSE]
  rm(gene_rows)
  
  if (isTRUE(input$stats_normalize)) {
    validate_notify(need(!is.null(lib_sizes), "Library sizes are unavailable. Re-lock your data in Data Setup."))
    expr_df <- cpm_normalize_expr(expr_df, lib_sizes)
    y_lab <- "Counts Per Million (CPM)"
  } else {
    expr_df[] <- lapply(expr_df, as.numeric)
    y_lab <- "Raw Expression Counts"
  }
  expr_df$Gene <- df[tolower(df[[gene_col_index]]) %in% tolower(true_genes), gene_col_index]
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
  }
  
  plot_df <- pivot_longer(expr_df, cols = -Gene, names_to = "regex_id", values_to = "val")
  rm(expr_df)
  plot_df <- merge(
    plot_df,
    slim_metadata(meta, c(input$user_bio_sample_col, input$user_cell_col, input$stats_split_by)),
    by = "regex_id"
  )
  rm(meta)
  plot_df <- plot_df[plot_df[[input$user_cell_col]] == input$stats_celltype, , drop = FALSE]
  plot_df$Group <- as.factor(plot_df[[input$stats_split_by]])
  plot_df$Gene <- factor(plot_df$Gene, levels = sig_genes)
  
  stats_plot_data(list(data = plot_df, y_label = y_lab, sig_genes = sig_genes))
  stats_plot_trigger(TRUE)
})

output$stats_main_plot <- renderPlotly({
  req(stats_plot_trigger(), stats_plot_data())
  
  bundle <- stats_plot_data()
  plot_df <- bundle$data
  selected_pal <- resolve_group_fill_colors(
    levels(plot_df$Group), input$stats_split_by,
    active_color_maps(user_color_maps())
  )
  leg_title <- paste0("Group (α = ", input$p_cutoff, ")")
  
  sig_annot <- lapply(levels(plot_df$Gene), function(g) {
    gene_data <- plot_df[plot_df$Gene == g, , drop = FALSE]
    if (nrow(gene_data) == 0) return(NULL)
    max_y <- max(gene_data$val, na.rm = TRUE)
    min_y <- min(gene_data$val, na.rm = TRUE)
    y_range <- max(max_y - min_y, 1)
    y_bar <- max_y + (y_range * 0.08)
    y_star <- y_bar + (y_range * 0.02)
    data.frame(
      Gene = g,
      y_bar = y_bar,
      y_star = y_star,
      stringsAsFactors = FALSE
    )
  })
  sig_df <- do.call(rbind, sig_annot)
  
  set.seed(42)
  p <- ggplot(plot_df, aes(x = !!sym(input$user_cell_col), y = val, fill = Group)) +
    geom_boxplot(
      outlier.shape = NA, outlier.color = NA, outlier.alpha = 0, alpha = 0.8,
      position = position_dodge(width = 0.75)
    ) +
    geom_jitter(
      aes(group = Group), color = "#334155", size = 1.2, alpha = 0.6,
      position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75)
    ) +
    facet_wrap(~Gene, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = selected_pal) +
    theme_bw(base_size = 14) +
    labs(x = "Cell Type", y = bundle$y_label, fill = leg_title) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      panel.border = element_rect(color = "#cbd5e1", fill = NA),
      strip.text = element_text(face = "bold", size = 13)
    )
  
  if (!is.null(sig_df) && nrow(sig_df) > 0) {
    sig_df$Gene <- factor(sig_df$Gene, levels = levels(plot_df$Gene))
    p <- p +
      geom_segment(
        data = sig_df,
        aes(x = 0.65, xend = 1.35, y = y_bar, yend = y_bar),
        inherit.aes = FALSE,
        color = "#1e293b", linewidth = 0.6
      ) +
      geom_text(
        data = sig_df,
        aes(x = 1, y = y_star, label = "*"),
        inherit.aes = FALSE,
        size = 6, color = "#1e293b", fontface = "bold"
      )
  }
  
  store_export_plot("statistical_analysis", p)
  plt <- ggplotly(p, tooltip = c("x", "y", "fill")) %>%
    layout(
      boxmode = "group",
      margin = list(t = 60, r = 120, b = 80, l = 70)
    ) %>%
    config(displaylogo = FALSE)
  
  for (i in seq_along(plt$x$data)) {
    if (identical(plt$x$data[[i]]$type, "box")) {
      plt$x$data[[i]]$marker <- list(opacity = 0)
    }
  }
  plt
})

# UI renderers for dynamic stats plots
output$stats_plots_header <- renderUI({
  req(stats_plot_trigger(), stats_plot_data())
  div(
    h4("Significant Statistical Visualization"),
    div(class = "plot-box", style = "margin-bottom: 40px;",
        uiOutput("dynamic_stats_plot_ui")
    )
  )
})

output$dynamic_stats_plot_ui <- renderUI({
  req(stats_plot_trigger(), stats_plot_data())
  sig_genes <- stats_plot_data()$sig_genes
  if (length(sig_genes) == 0) {
    return(div("No significant genes to visualize.", style = "color: #94a3b8; font-style: italic;"))
  }
  plot_height <- max(450, 320 * length(sig_genes))
  plotlyOutput("stats_main_plot", height = paste0(plot_height, "px"))
})
output$stats_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable feature-wise statistical analysis.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  }
  if (is.null(stats_results())) {
    return(div("Configure your test parameters and click 'Run Statistical Tests' to view results.", style = "color: #94a3b8; font-style: italic; margin-top: 15px;"))
  }
  div(class = "plot-box", DTOutput("stats_table"))
})
output$stats_table <- renderDT({
  req(stats_results())
  
  datatable(stats_results(), rownames = FALSE,
            options = app_dt_options(),
            class = "display stripe hover compact nowrap") %>%
    formatStyle(
      'Result_Type',
      target = 'row',
      backgroundColor = styleEqual('Post-hoc', '#ecfdf5'),
      borderLeft = styleEqual('Post-hoc', '4px solid #94cbbf')
    ) %>%
    formatStyle(
      c('Feature', 'Comparison', 'Test', 'Grouping_Column'),
      target = 'cell',
      valueColumns = 'Result_Type',
      color = styleEqual('Post-hoc', '#047857'),
      fontStyle = styleEqual('Post-hoc', 'italic')
    ) %>%
    formatStyle(
      'Comparison',
      target = 'cell',
      valueColumns = 'Result_Type',
      paddingLeft = styleEqual('Post-hoc', '32px')
    )
}, server = TRUE)
output$download_stats <- downloadHandler(
  filename = function() {
    paste("Statistical_Results_", Sys.Date(), ".csv", sep = "")
  },
  content = function(file) {
    write.csv(stats_results(), file, row.names = FALSE)
  }
)
