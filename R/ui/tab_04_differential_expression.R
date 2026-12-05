# UI for the "Differential Expression" tab.
# DESeq2 transcriptome-wide differential expression

differential_expression_tab_ui <- function() {
  tabPanel("Differential Expression", value = "tab_de",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Differential Expression"),
          actionButton("reset_de", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Transcriptome-wide differential expression with DESeq2."),
        
        div(class = "ui-card",
          selectInput("de_celltype", "Target Cell Type:", choices = NULL),
          selectInput("de_design_factor", "Design Factor:", choices = NULL),
          selectInput("de_reference", "Reference Group:", choices = NULL),
          selectInput("de_target", "Target Group:", choices = NULL),
          checkboxInput("de_use_pairing", "Use paired analysis", value = FALSE),
          conditionalPanel(
            condition = "input.de_use_pairing == true",
            selectInput("de_pair_factor", "Pair Samples By:", choices = NULL),
            uiOutput("de_pairing_validation_msg")
          ),
          selectInput("de_p_adjust", "FDR Correction Method:", choices = c("BH (Benjamini-Hochberg)" = "BH", "Bonferroni" = "bonferroni", "Holm" = "holm", "None" = "none"), selected = "BH"),
          numericInput("de_fdr", "Adjusted P-Value Threshold:", value = 0.05, min = 0, max = 1, step = 0.01),
          numericInput("de_lfc", "Absolute log2 Fold-Change Threshold:", value = 1, min = 0, max = 10, step = 0.1),
          helpText(style="font-size: 12px; color: #dc2626; font-style: italic;", "DESeq2 uses raw integer counts only. CPM normalization is not applied here.")
        ),
        
        div(class = "ui-card",
          helpText(style="font-size: 12px; color: #64748b; margin-top: 0;",
                   "Volcano options below update instantly — no need to re-run DESeq2."),
          div(class = "de-top-highlight-row", style = "display: flex; align-items: flex-end; gap: 10px; margin-bottom: 14px;",
            div(style = "flex-shrink: 0; padding-bottom: 2px;",
                checkboxInput("de_show_top", "Highlight Top X Significant Genes:", value = FALSE)
            ),
            div(style = "width: 88px; margin-bottom: 0;",
                numericInput("de_top_n", label = NULL, value = 10, min = 1, max = 50, step = 1)
            )
          ),
          helpText(style="margin-bottom:10px; margin-top: 0; font-weight:600; color:#475569;", "Manual Genes to Highlight (Optional):"),
          div(style = "display: flex; gap: 10px; margin-bottom: 10px;",
              actionButton("sync_genes_de", "Sync Genes", class = "btn-sync", style="margin: 0;"),
              actionButton("clear_de_genes", "Clear All", class = "btn-reset", style="margin: 0; width: 100%;")
          ),
          selectizeInput("de_highlight", label = NULL, choices = NULL, multiple = TRUE,
                         options = list(placeholder = "Search Genes...", maxItems = 30, plugins = list('remove_button'))),
          fileInput("de_gene_upload", "Or bulk upload a Gene List (.csv)", accept = c(".csv", ".txt"))
        ),
        
        disabled(actionButton("run_de", "Run DE Analysis", class = "btn-visualize", style = "width: 100%; margin-bottom: 10px;")),
        hidden(downloadButton("download_de", "Download Full DE Table (.csv)", class = "btn-download"))
      ),
      mainPanel(
        width = 8,
        h4("Interactive Volcano Plot"),
        uiOutput("de_missing_genes_msg"),
        uiOutput("de_plot_ui"),
        h4("Differential Expression Results", style = "margin-top: 40px;"),
        uiOutput("de_table_ui")
      )
    )
  )
}
