# UI for the "GSVA" tab.
# Pathway activity scores per sample

gsva_tab_ui <- function() {
  tabPanel("GSVA", value = "tab_gsva",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("GSVA"),
          actionButton("reset_gsva", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Score pathway activity in each sample, then visualize like individual genes."),
        
        div(class = "ui-card",
          h5("Gene Set Sources", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectInput("gsva_source", "Source:",
                      choices = c("MSigDB Database" = "db",
                                  "Custom Upload" = "custom",
                                  "Database + Custom" = "both"),
                      selected = "db"),
          
          conditionalPanel(
            condition = "input.gsva_source == 'db' || input.gsva_source == 'both'",
            selectInput("gsva_collection", "MSigDB Collection:",
                        choices = MSIGDB_COLLECTION_CHOICES,
                        selected = "Hallmark"),
            helpText(style = "font-size: 12px; color: #64748b;",
                     "Gene sets are bundled with the app — pick a collection, then search and select pathways."),
            selectizeInput("gsva_db_sets", "Search Database Gene Sets:", choices = NULL, multiple = TRUE,
                           options = list(placeholder = "Search pathways...", maxOptions = 200, plugins = list("remove_button")))
          ),
          
          conditionalPanel(
            condition = "input.gsva_source == 'custom' || input.gsva_source == 'both'",
            downloadButton("download_gsva_synced_pathway", "Export Synced Genes as Custom Pathway (.csv)",
                           class = "btn-sync", style = "width: 100%; margin-bottom: 10px;"),
            fileInput("gsva_gene_sets_upload", "Upload Custom Gene Set File(s):",
                      accept = c(".csv", ".txt", ".gmt"), multiple = TRUE),
            helpText(style = "font-size: 12px; color: #64748b;",
                     "Upload one or more files — each is stored separately. Formats: GMT, two-column CSV (SetName, Gene), or one-column CSV."),
            uiOutput("gsva_custom_sets_msg"),
            uiOutput("gsva_uploaded_files_ui")
          )
        ),
        
        div(class = "ui-card",
          h5("GSVA Parameters", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectInput("gsva_method", "Algorithm:",
                      choices = c("GSVA" = "gsva", "ssGSEA" = "ssgsea", "Z-Score" = "zscore"),
                      selected = "gsva"),
          selectInput("gsva_count_type", "Count Transformation:",
                      choices = c("Raw" = "raw", "log (log2(x + 1))" = "log", "CPM" = "cpm"),
                      selected = "log"),
          fluidRow(
            column(6, numericInput("gsva_min_size", "Min Gene Set Size:", value = 10, min = 1, step = 1)),
            column(6, numericInput("gsva_max_size", "Max Gene Set Size:", value = 500, min = 2, step = 1))
          ),
          conditionalPanel(
            condition = "input.gsva_method == 'gsva'",
            selectInput("gsva_kcdf", "Kernel (kcdf):",
                        choices = c("Auto" = "auto", "Gaussian (log-scale data)" = "Gaussian", "Poisson (counts)" = "Poisson"),
                        selected = "auto"),
            numericInput("gsva_tau", "Tau:", value = 1, min = 0, step = 0.1),
            checkboxInput("gsva_max_diff", "Max Diff (mx.diff)", value = TRUE)
          ),
          conditionalPanel(
            condition = "input.gsva_method == 'ssgsea'",
            numericInput("gsva_alpha", "Alpha:", value = 0.25, min = 0, max = 1, step = 0.05),
            checkboxInput("gsva_ssgsea_norm", "Normalize ssGSEA Scores", value = TRUE)
          ),
          disabled(actionButton("run_gsva", "Run GSVA", class = "btn-visualize", style = "width: 100%; margin-top: 8px;"))
        ),
        
        div(class = "ui-card",
          h5("Visualization Options", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectizeInput("gsva_split_by", "Color & Split Plot By (up to 3):", choices = NULL, multiple = TRUE,
                         options = list(maxItems = 3, plugins = list("remove_button"))),
          checkboxGroupInput("gsva_cell_types", "Cell Types to Include:", choices = NULL),
          selectizeInput("gsva_plot_sets", "Pathways to Plot (max 15):", choices = NULL, multiple = TRUE,
                         options = list(placeholder = "Select pathways after running GSVA...", maxItems = 15, plugins = list("remove_button"))),
          disabled(actionButton("visualize_gsva", "Generate Pathway Plots", class = "btn-accent", style = "width: 100%; margin-bottom: 10px;")),
          hidden(downloadButton("download_gsva", "Download GSVA Scores (.csv)", class = "btn-download"))
        )
      ),
      mainPanel(
        width = 8,
        h4("Pathway Enrichment Scores (GSVA)"),
        uiOutput("gsva_status_ui"),
        uiOutput("gsva_table_ui"),
        h4("Pathway Activity Visualization", style = "margin-top: 40px;"),
        div(class = "plot-box", uiOutput("dynamic_gsva_plot_ui"))
      )
    )
  )
}
