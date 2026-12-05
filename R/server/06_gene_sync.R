# SERVER module — Cross-tab gene sync / clear / bulk upload (Visualization, Stats, DE, ML)
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

# ---------------------------------------------------------------------------
# SERVER — Cross-tab gene sync / clear / bulk upload (Viz, Stats, DE, ML)
# ---------------------------------------------------------------------------
observeEvent(input$clear_plots_genes, { updateSelectizeInput(session, "gene_input", selected = character(0)) })
observeEvent(input$sync_genes_plots, {
  combined <- unique(c(input$gene_input, input$stats_genes, input$de_highlight))
  updateSelectizeInput(session, "gene_input", selected = combined)
  showNotification("Added genes from other tabs.", type = "message")
})

observeEvent(input$gene_upload, {
  req(input$gene_upload)
  uploaded_genes <- read_gene_list_csv(input$gene_upload$datapath)
  merged <- add_uploaded_genes(uploaded_genes, all_available_genes(), input$gene_input, max_genes = 15, context_label = "genes")
  updateSelectizeInput(session, "gene_input", selected = merged)
  shinyjs::reset("gene_upload")
})

observeEvent(input$clear_stats_genes, { updateSelectizeInput(session, "stats_genes", selected = character(0)) })
observeEvent(input$sync_genes_stats, {
  combined <- unique(c(input$stats_genes, input$gene_input, input$de_highlight))
  updateSelectizeInput(session, "stats_genes", selected = combined)
  showNotification("Added genes from other tabs.", type = "message")
})

observeEvent(input$stats_gene_upload, {
  req(input$stats_gene_upload)
  uploaded_genes <- read_gene_list_csv(input$stats_gene_upload$datapath)
  merged <- add_uploaded_genes(uploaded_genes, all_available_genes(), input$stats_genes, max_genes = 100, context_label = "genes")
  updateSelectizeInput(session, "stats_genes", selected = merged)
  shinyjs::reset("stats_gene_upload")
})

observeEvent(input$clear_de_genes, { updateSelectizeInput(session, "de_highlight", selected = character(0)) })
observeEvent(input$sync_genes_de, {
  combined <- unique(c(input$de_highlight, input$gene_input, input$stats_genes))
  updateSelectizeInput(session, "de_highlight", selected = combined)
  showNotification("Added genes from other tabs.", type = "message")
})

observeEvent(input$de_gene_upload, {
  req(input$de_gene_upload)
  uploaded_genes <- read_gene_list_csv(input$de_gene_upload$datapath)
  merged <- add_uploaded_genes(uploaded_genes, all_available_genes(), input$de_highlight, max_genes = 30, context_label = "genes")
  updateSelectizeInput(session, "de_highlight", selected = merged)
  shinyjs::reset("de_gene_upload")
})

observeEvent(input$clear_ml_genes, { updateSelectizeInput(session, "ml_genes", selected = character(0)) })
observeEvent(input$sync_genes_ml, {
  combined <- unique(c(input$ml_genes, input$gene_input, input$stats_genes, input$de_highlight))
  updateSelectizeInput(session, "ml_genes", selected = combined)
  showNotification("Added genes from other tabs.", type = "message")
})
observeEvent(input$ml_gene_upload, {
  req(input$ml_gene_upload)
  uploaded_genes <- read_gene_list_csv(input$ml_gene_upload$datapath)
  merged <- add_uploaded_genes(uploaded_genes, all_available_genes(), input$ml_genes, max_genes = 50, context_label = "genes")
  updateSelectizeInput(session, "ml_genes", selected = merged)
  shinyjs::reset("ml_gene_upload")
})
observeEvent(input$ml_genes, {
  if (length(input$ml_genes) > 50) {
    showNotification("Maximum 50 genes for machine learning. Keeping the first 50.", type = "warning", duration = 5)
    updateSelectizeInput(session, "ml_genes", selected = input$ml_genes[1:50])
  }
})
output$summary <- renderText({
  if (input$analyze == 0) return("Awaiting data upload. Upload both files and lock your data to continue.")
  req(dataset_data(), metadata_raw(), input$user_bio_sample_col, input$user_cell_col)
  metadata <- metadata_raw()
  
  unique_samples <- unique(metadata[[input$user_bio_sample_col]])
  unique_samples <- unique_samples[unique_samples != "" & !is.na(unique_samples)]
  num_samples <- length(unique_samples)
  
  unique_cells <- unique(metadata[[input$user_cell_col]])
  unique_cells <- unique_cells[unique_cells != "" & !is.na(unique_cells)]
  num_cells <- length(unique_cells)
  
  paste0("This Dataset has ", num_samples, " samples with ", num_cells, " cell types.")
})
