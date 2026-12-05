# SERVER module — Tab: Data Setup
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).


#############################################################################
# TAB: Data Setup  (SERVER)
# File upload selectors, Lock & Load, summary, optional group color maps
#############################################################################
output$setup_selectors <- renderUI({
  req(metadata_raw())
  cols <- colnames(metadata_raw())
  
  valid_sample_cols <- cols[!grepl("(?i)pseudobulk|cell|type|annotation|cluster", cols)]
  guess_bio_sample <- grep("(?i)sample|patient|donor", valid_sample_cols, value = TRUE)
  guess_bio_sample <- if(length(guess_bio_sample) > 0) guess_bio_sample[1] else valid_sample_cols[1]
  
  valid_cell_cols <- cols[!grepl("(?i)pseudobulk|sample|patient|donor", cols)]
  guess_cell <- grep("(?i)cell|type|annotation|cluster", valid_cell_cols, value = TRUE)
  guess_cell <- if(length(guess_cell) > 0) guess_cell[1] else valid_cell_cols[1]
  
  tagList(
    selectInput("user_bio_sample_col", "Sample ID Column:", choices = cols, selected = guess_bio_sample),
    selectInput("user_cell_col", "Cell Type Column:", choices = cols, selected = guess_cell)
  )
})

output$color_panel_lock_msg <- renderUI({
  if (isTRUE(is_locked())) return(NULL)
  div(class = "color-panel-disabled-msg", "Lock your data in the sidebar to configure group colors.")
})

observe({
  if (isTRUE(is_locked())) {
    shinyjs::removeClass("color_panel_block", "color-panel-disabled")
    shinyjs::addClass("color_panel_block", "color-panel-active")
  } else {
    shinyjs::removeClass("color_panel_block", "color-panel-active")
    shinyjs::addClass("color_panel_block", "color-panel-disabled")
  }
})

sync_color_maps_for_column <- function(col, levs) {
  if (is.null(col) || !nzchar(col) || length(levs) == 0 || length(levs) > 20) {
    return(invisible(NULL))
  }
  pal <- default_palette(length(levs))
  names(pal) <- levs
  for (i in seq_along(levs)) {
    val <- input[[color_input_id(col, i)]]
    if (!is.null(val) && nzchar(val)) pal[i] <- val
  }
  maps <- isolate(user_color_maps())
  if (is.null(maps)) maps <- list()
  maps[[col]] <- pal
  user_color_maps(maps)
}

output$color_map_ui <- renderUI({
  color_ui_version()
  req(is_locked(), nzchar(input$color_map_column))
  levs <- color_map_levels()
  if (length(levs) == 0) {
    levs <- sort(unique(as.character(na.omit(metadata_raw()[[input$color_map_column]]))))
  }
  if (length(levs) > 20) {
    return(helpText("This column has more than 20 groups. Choose a simpler column.",
                    style = "color: #dc2626; font-size: 13px;"))
  }
  if (length(levs) == 0) return(NULL)
  
  col <- input$color_map_column
  saved <- isolate(user_color_maps())[[col]]
  locked <- isTRUE(colors_locked())
  cols <- default_palette(length(levs))
  
  if (locked) {
    return(tagList(
      helpText("Group colors are locked. Click Reset Colors to edit again.",
               style = "color: #64748b; font-size: 13px; margin-bottom: 10px;"),
      lapply(seq_along(levs), function(i) {
        val <- if (!is.null(saved) && levs[i] %in% names(saved)) saved[[levs[i]]] else cols[i]
        div(
          class = "color-swatch-row",
          tags$span(class = "color-swatch", style = paste0("background-color:", val, ";")),
          tags$span(levs[i])
        )
      })
    ))
  }
  
  tagList(
    lapply(seq_along(levs), function(i) {
      val <- if (!is.null(saved) && levs[i] %in% names(saved)) saved[[levs[i]]] else cols[i]
      native_color_input(
        inputId = color_input_id(col, i),
        label = levs[i],
        value = val
      )
    })
  )
})

observeEvent(input$color_map_column, {
  req(metadata_raw())
  new_col <- input$color_map_column
  old_col <- isolate(prev_color_column())
  
  if (!isTRUE(colors_locked()) && nzchar(old_col)) {
    old_levs <- isolate(color_map_levels())
    if (length(old_levs) > 0) {
      sync_color_maps_for_column(old_col, old_levs)
    }
  }
  
  if (!nzchar(new_col)) {
    color_map_levels(character())
    prev_color_column("")
    color_ui_version(color_ui_version() + 1)
    return()
  }
  
  levs <- sort(unique(as.character(na.omit(metadata_raw()[[new_col]]))))
  color_map_levels(levs)
  prev_color_column(new_col)
  color_ui_version(color_ui_version() + 1)
}, ignoreInit = TRUE)

observe({
  req(is_locked(), !isTRUE(colors_locked()), nzchar(input$color_map_column))
  levs <- color_map_levels()
  if (length(levs) == 0) return()
  col <- input$color_map_column
  vals <- vapply(seq_along(levs), function(i) {
    val <- input[[color_input_id(col, i)]]
    if (is.null(val)) "" else as.character(val)
  }, character(1))
  if (!any(nzchar(vals))) return()
  sync_color_maps_for_column(col, levs)
})

observeEvent(input$lock_colors, {
  req(is_locked(), nzchar(input$color_map_column))
  sync_color_maps_for_column(input$color_map_column, color_map_levels())
  colors_locked(TRUE)
  color_ui_version(color_ui_version() + 1)
  n_cols <- length(user_color_maps())
  showNotification(
    paste0("Group colors locked (", n_cols, " column", if (n_cols == 1) "" else "s", " saved)."),
    type = "message", duration = 3
  )
})

observeEvent(input$reset_colors, {
  colors_locked(FALSE)
  user_color_maps(list())
  color_map_levels(character())
  prev_color_column("")
  updateSelectInput(session, "color_map_column", selected = "")
  color_ui_version(color_ui_version() + 1)
  showNotification("Group colors cleared. Select a column to configure new colors.", type = "message", duration = 4)
})

observe({
  if (isTRUE(input$de_show_top)) {
    shinyjs::enable("de_top_n")
  } else {
    shinyjs::disable("de_top_n")
  }
})

observe({
  if (isTRUE(input$enrich_show_top)) {
    shinyjs::enable("enrich_top_n")
  } else {
    shinyjs::disable("enrich_top_n")
  }
})

observe({
  if (isTRUE(colors_locked())) {
    shinyjs::disable("lock_colors")
    shinyjs::disable("color_map_column")
  } else if (isTRUE(is_locked()) && nzchar(input$color_map_column %||% "")) {
    shinyjs::enable("lock_colors")
    shinyjs::enable("color_map_column")
  } else {
    shinyjs::disable("lock_colors")
    if (isTRUE(is_locked())) shinyjs::enable("color_map_column")
  }
})
dataset_data <- eventReactive(input$analyze, {
  read.csv(input$dataset$datapath, check.names=FALSE, stringsAsFactors=FALSE)
})

observeEvent(input$analyze, {
  show_loading_modal("Processing Data & Aligning Headers...")
  on.exit(stop_loading_modal(), add = TRUE)
  
  shinyjs::disable("dataset")
  shinyjs::disable("metadata")
  shinyjs::disable("user_bio_sample_col")
  shinyjs::disable("user_cell_col")
  shinyjs::disable("analyze")
  
  shinyjs::addClass("analyze", "btn-locked")
  updateActionButton(session, "analyze", label = "System Locked")
  
  is_locked(TRUE)
  shinyjs::removeClass(selector = "body", class = "unlocked")
  
  if (nzchar(isolate(input$color_map_column))) {
    levs <- sort(unique(as.character(na.omit(metadata_raw()[[input$color_map_column]]))))
    color_map_levels(levs)
    sync_color_maps_for_column(input$color_map_column, levs)
    color_ui_version(color_ui_version() + 1)
  }
  
  req(metadata_raw())
  
 df <- dataset_data()
  clean_dataset_names <- clean_colnames(colnames(df))
  
  # APPLY the cleaned names to df before computing library sizes
  colnames(df) <- clean_dataset_names 
  
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  if (!is.na(gene_col_index)) {
    lib_sizes_cache(compute_lib_sizes(df, gene_col_index))
  }
  
  metadata_locked(add_regex_id(
    metadata_raw(), input$user_bio_sample_col, input$user_cell_col, clean_dataset_names
  ))
  free_memory()
  
  all_meta_cols <- colnames(metadata_locked())
  combined_cols <- grep("(?i)pseudobulk|celltype_sample|sample_cell|concat", all_meta_cols, value = TRUE)
  
  valid_split_cols <- Filter(function(col) {
    data <- metadata_locked()[[col]]
    !(col %in% c(input$user_bio_sample_col, input$user_cell_col, combined_cols, "regex_id")) &&
    (!is.numeric(data) || length(unique(na.omit(data))) < 15)
  }, all_meta_cols)
  
  updateSelectizeInput(session, "split_by", choices = valid_split_cols, server = TRUE)
  updateSelectInput(session, "stats_split_by", choices = valid_split_cols)
  updateSelectInput(session, "de_design_factor", choices = valid_split_cols)
  updateSelectInput(session, "color_map_column", choices = c("Select a column..." = "", valid_split_cols))
  
  pair_choices <- get_de_pair_column_choices(all_meta_cols, input$user_cell_col)
  pair_selected <- if (input$user_bio_sample_col %in% pair_choices) {
    input$user_bio_sample_col
  } else if (length(pair_choices) > 0) {
    pair_choices[1]
  } else {
    NULL
  }
  updateSelectInput(session, "de_pair_factor", choices = pair_choices, selected = pair_selected)
  
  updateSelectizeInput(session, "gsva_split_by", choices = valid_split_cols, server = TRUE)
  
  cell_options <- unique(metadata_locked()[[input$user_cell_col]])
  updateCheckboxGroupInput(session, "cell_types", choices = cell_options, selected = cell_options)
  updateCheckboxGroupInput(session, "gsva_cell_types", choices = cell_options, selected = cell_options)
  updateSelectInput(session, "de_celltype", choices = cell_options)
  updateSelectInput(session, "stats_celltype", choices = cell_options)
  ml_group_choices <- unique(c(input$user_cell_col, valid_split_cols))
  updateSelectInput(session, "ml_group_col", choices = ml_group_choices, selected = input$user_cell_col)
  ml_cov_choices <- setdiff(valid_split_cols, c(input$user_bio_sample_col, input$user_cell_col))
  updateSelectizeInput(session, "ml_covariates", choices = ml_cov_choices, selected = character(0), server = TRUE)
  
  df <- dataset_data()
  clean_dataset_names <- gsub("[^a-z0-9]", "", tolower(colnames(df)))
  gene_col_index <- which(clean_dataset_names %in% c("gene", "genes"))[1]
  
  if (!is.na(gene_col_index)) {
    numeric_meta_cols <- names(metadata_locked())[sapply(metadata_locked(), function(x) {
      suppressWarnings(all(!is.na(as.numeric(as.character(na.omit(x))))))
    })]
    
    genes <- unique(df[[gene_col_index]])
    combined_features <- unique(c(genes, numeric_meta_cols))
    
    ml_expression_genes(genes)
    all_available_genes(combined_features)
    updateSelectizeInput(session, "gene_input", choices = combined_features, server = TRUE) 
    updateSelectizeInput(session, "stats_genes", choices = combined_features, server = TRUE) 
    updateSelectizeInput(session, "de_highlight", choices = combined_features, server = TRUE)
    updateSelectizeInput(session, "ml_genes", choices = genes, server = TRUE)
  }
})

observeEvent(input$ml_group_col, {
  req(is_locked(), input$ml_group_col)
  meta <- get_analysis_metadata()
  vals <- sort(unique(trimws(as.character(meta[[input$ml_group_col]]))))
  vals <- vals[!is.na(vals) & nzchar(vals)]
  if (length(vals) == 0) return()
  updateSelectInput(session, "ml_positive_class", choices = vals, selected = vals[1])
  updateSelectInput(session, "ml_negative_class", choices = vals,
                    selected = if (length(vals) > 1) vals[2] else vals[1])
}, ignoreInit = TRUE)

output$ml_validation_msg <- renderUI({
  if (!is_locked()) return(NULL)
  if (is.null(input$ml_group_col) || !nzchar(input$ml_group_col) ||
      is.null(input$ml_positive_class) || !nzchar(input$ml_positive_class) ||
      length(input$ml_genes) == 0) {
    return(div(class = "instruction-box",
      "Choose an outcome column, positive class, and at least one gene, then click Run Machine Learning Analysis."))
  }
  if (identical(input$ml_comparison, "two_group") &&
      (is.null(input$ml_negative_class) || !nzchar(input$ml_negative_class) ||
       identical(input$ml_positive_class, input$ml_negative_class))) {
    return(div(
      style = "background-color: #f8fafc; border-left: 4px solid #4a8c82; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-top: 10px; margin-bottom: 15px; box-shadow: 0 1px 3px rgba(0,0,0,0.05);",
      tags$b("Selection Mismatch: "), "Choose two different classes for two-group comparison."
    ))
  }
  NULL
})

observeEvent(input$de_design_factor, {
  req(input$de_design_factor, metadata_raw())
  opts <- unique(na.omit(metadata_raw()[[input$de_design_factor]]))
  updateSelectInput(session, "de_reference", choices = opts, selected = opts[1])
  updateSelectInput(session, "de_target", choices = opts, selected = if(length(opts)>1) opts[2] else opts[1])
})

observeEvent(input$de_use_pairing, {
  req(is_locked(), metadata_raw(), isTRUE(input$de_use_pairing))
  all_meta_cols <- names(metadata_raw())
  pair_choices <- get_de_pair_column_choices(all_meta_cols, input$user_cell_col)
  pair_selected <- input$de_pair_factor
  if (is.null(pair_selected) || !pair_selected %in% pair_choices) {
    pair_selected <- if (input$user_bio_sample_col %in% pair_choices) {
      input$user_bio_sample_col
    } else if (length(pair_choices) > 0) {
      pair_choices[1]
    } else {
      NULL
    }
  }
  updateSelectInput(session, "de_pair_factor", choices = pair_choices, selected = pair_selected)
}, ignoreInit = TRUE)
observeEvent(input$stats_genes, {
  if (length(input$stats_genes) > 100) {
    showNotification("Maximum of 100 genes allowed for statistical tests. Additional genes removed.", type = "error", duration = 8)
    updateSelectizeInput(session, "stats_genes", selected = input$stats_genes[1:100])
  }
}, ignoreInit = TRUE)
observeEvent(input$gene_input, {
  if (length(input$gene_input) > 15) {
    showNotification("Error: Maximum of 15 genes allowed for plotting. Additional genes removed.", type = "error", duration = 8)
    updateSelectizeInput(session, "gene_input", selected = input$gene_input[1:15])
  }
}, ignoreInit = TRUE)
