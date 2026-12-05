# SERVER module — Tab gating (data must be locked; enrichment needs DE results) and button enablers
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

# ---------------------------------------------------------------------------
# SERVER — Tab gating (must lock data; enrichment needs DE results first)
# ---------------------------------------------------------------------------
observeEvent(input$main_tabs, {
  if (!is_locked() && input$main_tabs != "tab_setup") {
    updateTabsetPanel(session, "main_tabs", selected = "tab_setup")
    showNotification("Please complete data upload and click 'Lock & Load Data' to unlock this tab.", type = "error", duration = 5)
    return()
  }
  if (input$main_tabs == "tab_enrich" && is.null(de_results())) {
    updateTabsetPanel(session, "main_tabs", selected = "tab_de")
    showNotification("Run DESeq2 in the Differential Expression tab before using Pathway Enrichment.", type = "error", duration = 6)
  }
}, ignoreInit = TRUE)

observe({
  if (!is.null(input$dataset) && !is.null(input$metadata)) {
    shinyjs::enable("analyze")
  } else {
    shinyjs::disable("analyze")
  }
})

observe({
  if (length(input$gene_input) > 0 && length(input$cell_types) > 0) {
    shinyjs::enable("visualize")
  } else {
    shinyjs::disable("visualize")
  }
})

output$stats_validation_msg <- renderUI({
  if(!is_locked() || is.null(input$stats_celltype) || input$stats_celltype == "" || is.null(input$stats_split_by) || input$stats_split_by == "" || is.null(input$choose_test) || input$choose_test == "") return(NULL)
  
  meta <- metadata_raw()
  meta_ct <- meta[trimws(as.character(meta[[input$user_cell_col]])) == input$stats_celltype, , drop = FALSE]
  col <- input$stats_split_by
  n_groups <- length(unique(na.omit(meta_ct[[col]])))
  test <- input$choose_test
  
  if (test %in% c("ttest", "mannw") && n_groups != 2) {
    return(div(style = "background-color: #f8fafc; border-left: 4px solid #4a8c82; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-top: 10px; margin-bottom: 15px; box-shadow: 0 1px 3px rgba(0,0,0,0.05);", 
               tags$b("Selection Mismatch: "), paste0("The '", col, "' column has ", n_groups, " groups within this cell type. Please select a 3+ group test (ANOVA or Kruskal).")))
  } else if (test %in% c("anova", "kruskal") && n_groups < 3) {
    return(div(style = "background-color: #f8fafc; border-left: 4px solid #4a8c82; color: #334155; border-radius: 4px; padding: 12px; font-size: 13.5px; margin-top: 10px; margin-bottom: 15px; box-shadow: 0 1px 3px rgba(0,0,0,0.05);", 
               tags$b("Selection Mismatch: "), paste0("The '", col, "' column has ", n_groups, " groups within this cell type. Please select a 2-group test (t-test or Mann-Whitney).")))
  }
  return(NULL)
})
observe({
  if ((input$choose_test %||% "") != "" && length(input$stats_genes) > 0 && (input$stats_celltype %||% "") != "") {
    meta <- isolate(metadata_raw()) 
    col <- input$stats_split_by
    
    if (is.null(meta) || is.null(col) || col == "") {
      shinyjs::disable("run_stats_btn")
      return()
    }
    
    meta_ct <- meta[trimws(as.character(meta[[input$user_cell_col]])) == input$stats_celltype, , drop = FALSE]
    n_groups <- length(unique(na.omit(meta_ct[[col]])))
    test <- input$choose_test
    
    is_invalid <- (test %in% c("ttest", "mannw") && n_groups != 2) || (test %in% c("anova", "kruskal") && n_groups < 3)
    
    if (is_invalid) {
      shinyjs::disable("run_stats_btn")
    } else {
      shinyjs::enable("run_stats_btn")
    }
  } else {
    shinyjs::disable("run_stats_btn")
  }
})

output$de_pairing_validation_msg <- renderUI({
  if (!isTRUE(input$de_use_pairing)) return(NULL)
  if (!is_locked() || is.null(input$de_celltype) || input$de_celltype == "" ||
      is.null(input$de_design_factor) || input$de_design_factor == "" ||
      is.null(input$de_reference) || input$de_reference == "" ||
      is.null(input$de_target) || input$de_target == "" ||
      input$de_reference == input$de_target ||
      is.null(input$de_pair_factor) || !nzchar(input$de_pair_factor)) {
    return(NULL)
  }
  
  df <- dataset_data()
  meta <- metadata_raw()
  
  clean_dataset_names <- gsub("[^a-z0-9]", "", tolower(colnames(df)))
  clean_sample <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_bio_sample_col]]))
  clean_cell <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_cell_col]]))
  combo1 <- paste0(clean_sample, clean_cell)
  combo2 <- paste0(clean_cell, clean_sample)
  meta$regex_id <- ifelse(combo1 %in% clean_dataset_names, combo1,
                          ifelse(combo2 %in% clean_dataset_names, combo2, NA))
  
  meta_ct <- meta[trimws(as.character(meta[[input$user_cell_col]])) == input$de_celltype, , drop = FALSE]
  meta_ct <- meta_ct[!is.na(meta_ct$regex_id) & meta_ct$regex_id %in% clean_dataset_names, , drop = FALSE]
  if (nrow(meta_ct) == 0) return(NULL)
  
  group <- trimws(as.character(meta_ct[[input$de_design_factor]]))
  keep_groups <- !is.na(group) & nzchar(group) & group %in% c(input$de_reference, input$de_target)
  meta_ct <- meta_ct[keep_groups, , drop = FALSE]
  group <- group[keep_groups]
  if (length(unique(group)) != 2) return(NULL)
  
  pair_eval <- evaluate_de_pairing(
    meta_ct, group, input$de_reference, input$de_target,
    TRUE, input$de_pair_factor, input$de_design_factor
  )
  
  if (!pair_eval$ok) {
    return(div(
      style = "background-color: #fef2f2; border-left: 4px solid #dc2626; color: #334155; border-radius: 4px; padding: 10px 12px; font-size: 13px; margin-top: 8px;",
      tags$b(style = "color: #dc2626;", "Pairing not possible: "), pair_eval$error
    ))
  }
  
  if (length(pair_eval$warnings) == 0) return(NULL)
  
  div(
    style = "background-color: #fffbeb; border-left: 4px solid #d97706; color: #334155; border-radius: 4px; padding: 10px 12px; font-size: 13px; margin-top: 8px;",
    tags$b(style = "color: #d97706;", "Pairing warning: "),
    paste(pair_eval$warnings, collapse = " ")
  )
})
observe({
  if (isTRUE(is_locked()) && (input$de_celltype %||% "") != "" && (input$de_design_factor %||% "") != "" && (input$de_reference %||% "") != "" && (input$de_target %||% "") != "" && (input$de_reference != input$de_target)) {
    if (isTRUE(input$de_use_pairing)) {
      df <- isolate(dataset_data())
      meta <- isolate(metadata_raw())
      if (is.null(df) || is.null(meta)) {
        shinyjs::disable("run_de")
        return()
      }
      
      clean_dataset_names <- gsub("[^a-z0-9]", "", tolower(colnames(df)))
      clean_sample <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_bio_sample_col]]))
      clean_cell <- gsub("[^a-z0-9]", "", tolower(meta[[input$user_cell_col]]))
      combo1 <- paste0(clean_sample, clean_cell)
      combo2 <- paste0(clean_cell, clean_sample)
      meta$regex_id <- ifelse(combo1 %in% clean_dataset_names, combo1,
                              ifelse(combo2 %in% clean_dataset_names, combo2, NA))
      
      meta_ct <- meta[trimws(as.character(meta[[input$user_cell_col]])) == input$de_celltype, , drop = FALSE]
      meta_ct <- meta_ct[!is.na(meta_ct$regex_id) & meta_ct$regex_id %in% clean_dataset_names, , drop = FALSE]
      if (nrow(meta_ct) == 0) {
        shinyjs::disable("run_de")
        return()
      }
      
      group <- trimws(as.character(meta_ct[[input$de_design_factor]]))
      keep_groups <- !is.na(group) & nzchar(group) & group %in% c(input$de_reference, input$de_target)
      meta_ct <- meta_ct[keep_groups, , drop = FALSE]
      group <- group[keep_groups]
      if (length(unique(group)) != 2) {
        shinyjs::disable("run_de")
        return()
      }
      
      pair_eval <- evaluate_de_pairing(
        meta_ct, group, input$de_reference, input$de_target,
        TRUE, input$de_pair_factor, input$de_design_factor
      )
      if (!pair_eval$ok) {
        shinyjs::disable("run_de")
        return()
      }
    }
    shinyjs::enable("run_de")
  } else {
    shinyjs::disable("run_de")
  }
})

# Stats Button Enabler
observe({
  if (!is.null(stats_results())) {
     if (any(stats_results()$Significant == "Yes", na.rm = TRUE)) {
        shinyjs::enable("visualize_stats")
     } else {
        shinyjs::disable("visualize_stats")
     }
  } else {
     shinyjs::disable("visualize_stats")
  }
})

selected_gsva_gene_sets <- reactive({
  sets <- list()
  
  if (input$gsva_source %in% c("db", "both")) {
    selected_db <- input$gsva_db_sets
    catalog <- msigdb_catalog()
    if (!is.null(selected_db) && length(selected_db) > 0 && !is.null(catalog)) {
      for (set_name in selected_db) {
        genes <- unique(catalog$gene_symbol[catalog$gs_name == set_name])
        genes <- genes[nzchar(genes)]
        if (length(genes) > 0) sets[[set_name]] <- genes
      }
    }
  }
  
  if (input$gsva_source %in% c("custom", "both")) {
    sets <- c(sets, custom_gene_sets())
  }
  
  sets
})

observe({
  req(is_locked())
  n_sets <- length(selected_gsva_gene_sets())
  if (n_sets > 0) {
    shinyjs::enable("run_gsva")
  } else {
    shinyjs::disable("run_gsva")
  }
})

observe({
  if (!is.null(gsva_results()) && length(input$gsva_plot_sets) > 0 && length(input$gsva_cell_types) > 0) {
    shinyjs::enable("visualize_gsva")
  } else {
    shinyjs::disable("visualize_gsva")
  }
})

observeEvent(input$gsva_collection, {
  apply_msigdb_collection(input$gsva_collection, msigdb_catalog, "gsva_db_sets")
}, ignoreInit = FALSE)

observeEvent(input$gsva_gene_sets_upload, {
  req(input$gsva_gene_sets_upload)
  existing_files <- custom_gene_set_files()
  existing_sets <- custom_gene_sets()
  
  for (i in seq_len(nrow(input$gsva_gene_sets_upload))) {
    path <- input$gsva_gene_sets_upload$datapath[i]
    original_name <- input$gsva_gene_sets_upload$name[i]
    file_sets <- parse_gene_set_upload(path, original_name)
    if (length(file_sets) == 0) next
    file_id <- paste0(original_name, "_", tools::md5sum(path))
    existing_files[[file_id]] <- list(
      name = original_name,
      sets = file_sets,
      uploaded_at = Sys.time()
    )
    existing_sets <- c(existing_sets, file_sets)
  }
  
  if (length(existing_files) == 0) {
    showNotification("No valid gene sets were found in the uploaded file(s).", type = "error", duration = 8)
    return()
  }
  
  custom_gene_set_files(existing_files)
  custom_gene_sets(existing_sets)
  showNotification(
    paste("Stored", length(existing_files), "custom file(s) with", length(existing_sets), "total gene set(s)."),
    type = "message"
  )
})

output$gsva_uploaded_files_ui <- renderUI({
  files <- custom_gene_set_files()
  if (length(files) == 0) return(NULL)
  div(class = "instruction-box", style = "margin-top: 8px;",
    tags$b("Stored custom files:"),
    tags$ul(lapply(files, function(f) {
      tags$li(paste0(f$name, " (", length(f$sets), " set", if (length(f$sets) == 1) "" else "s", ")"))
    }))
  )
})

output$download_gsva_synced_pathway <- downloadHandler(
  filename = function() paste0("Synced_Genes_Pathway_", Sys.Date(), ".csv"),
  content = function(file) {
    genes <- get_synced_genes()
    validate(need(
      length(genes) > 0,
      "No synced genes found. Select genes in Visualization, Stats, DE, or Machine Learning tabs first."
    ))
    df <- data.frame(SetName = "Synced_Genes", Gene = genes, stringsAsFactors = FALSE)
    write.csv(df, file, row.names = FALSE)
  }
)

enrich_has_gene_sets <- reactive({
  src <- input$enrich_source
  has_db <- src %in% c("db", "both") && !is.null(enrich_catalog()) && nrow(enrich_catalog()) > 0
  has_custom <- src %in% c("custom", "both") && length(enrich_custom_sets()) > 0
  if (identical(src, "db")) has_db
  else if (identical(src, "custom")) has_custom
  else has_db || has_custom
})

update_enrich_pathway_choices <- function() {
  paths <- character(0)
  
  if (!is.null(fgsea_results())) {
    paths <- c(paths, enrichment_pathway_names(fgsea_results()$df, "fgsea"))
  }
  if (!is.null(clusterprofiler_results())) {
    paths <- c(paths, enrichment_pathway_names(clusterprofiler_results()$df, "clusterprofiler"))
  }
  
  paths <- sort(unique(paths[nzchar(paths)]))
  current <- input$enrich_manual_pathways
  if (is.null(current)) current <- character(0)
  current <- intersect(current, paths)
  updateSelectizeInput(session, "enrich_manual_pathways", choices = paths, selected = current, server = TRUE)
}

observe({
  req(is_locked())
  has_de <- !is.null(de_results())
  if (has_de && isTRUE(enrich_has_gene_sets())) {
    shinyjs::enable("run_fgsea")
    shinyjs::enable("run_clusterprofiler")
  } else {
    shinyjs::disable("run_fgsea")
    shinyjs::disable("run_clusterprofiler")
  }
})

observe({
  src <- input$enrich_plot_source
  has_plot_source <- !is.null(src) && nzchar(src)
  has_results <- (identical(src, "fgsea") && !is.null(fgsea_results())) ||
    (identical(src, "clusterprofiler") && !is.null(clusterprofiler_results())) ||
    (identical(src, "both") && !is.null(fgsea_results()) && !is.null(clusterprofiler_results()))
  if (has_plot_source && has_results) {
    shinyjs::enable("visualize_enrich")
  } else {
    shinyjs::disable("visualize_enrich")
  }
})

observeEvent(input$enrich_collection, {
  apply_msigdb_collection(input$enrich_collection, enrich_catalog)
}, ignoreInit = FALSE)

observeEvent(input$enrich_gene_sets_upload, {
  req(input$enrich_gene_sets_upload)
  parsed_sets <- list()
  
  for (i in seq_len(nrow(input$enrich_gene_sets_upload))) {
    path <- input$enrich_gene_sets_upload$datapath[i]
    original_name <- input$enrich_gene_sets_upload$name[i]
    file_sets <- parse_gene_set_upload(path, original_name)
    if (length(file_sets) > 0) parsed_sets <- c(parsed_sets, file_sets)
  }
  
  if (length(parsed_sets) == 0) {
    showNotification("No valid gene sets were found in the uploaded file(s).", type = "error", duration = 8)
    return()
  }
  
  enrich_custom_sets(parsed_sets)
  showNotification(paste("Loaded", length(parsed_sets), "custom gene set(s)."), type = "message")
  shinyjs::reset("enrich_gene_sets_upload")
})

observeEvent(input$gsva_plot_sets, {
  if (length(input$gsva_plot_sets) > 15) {
    showNotification("Maximum of 15 pathways allowed for plotting. Extra selections removed.", type = "error", duration = 8)
    updateSelectizeInput(session, "gsva_plot_sets", selected = input$gsva_plot_sets[1:15])
  }
}, ignoreInit = TRUE)

metadata_raw <- reactive({
  req(input$metadata)
  read.csv(input$metadata$datapath, check.names=FALSE, stringsAsFactors=FALSE)
})
