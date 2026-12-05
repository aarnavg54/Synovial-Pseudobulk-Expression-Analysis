# UI for the "Pathways Enrichment" tab.
# fgsea + clusterProfiler (requires DESeq2 results)

pathway_enrichment_tab_ui <- function() {
  tabPanel("Pathways Enrichment", value = "tab_enrich",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Pathways Enrichment"),
          actionButton("reset_enrich", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Run pathway enrichment on DESeq2 results from the Differential Expression tab."),
        uiOutput("enrich_de_status_msg"),
        
        div(class = "ui-card",
          h5("Gene Set Sources", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectInput("enrich_source", "Source:",
                      choices = c("MSigDB Database" = "db",
                                  "Custom Upload" = "custom",
                                  "Database + Custom" = "both"),
                      selected = "db"),
          conditionalPanel(
            condition = "input.enrich_source == 'db' || input.enrich_source == 'both'",
            selectInput("enrich_collection", "MSigDB Collection:",
                        choices = MSIGDB_COLLECTION_CHOICES,
                        selected = "Hallmark"),
            helpText(style = "font-size: 12px; color: #64748b;",
                     "All pathways in the selected collection are tested automatically when you run enrichment.")
          ),
          conditionalPanel(
            condition = "input.enrich_source == 'custom' || input.enrich_source == 'both'",
            fileInput("enrich_gene_sets_upload", "Upload Custom Gene Set File(s):",
                      accept = c(".csv", ".txt", ".gmt"), multiple = TRUE),
            helpText(style = "font-size: 12px; color: #64748b;",
                     "Supported formats: GMT, two-column CSV (SetName, Gene), or one-column CSV."),
            uiOutput("enrich_custom_sets_msg")
          )
        ),
        
        div(class = "ui-card",
          h5("fgsea (Ranked DE List)", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectInput("fgsea_rank_method", "Rank Genes By:",
                      choices = c("P-value" = "pvalue",
                                  "Signed P-value (directional)" = "signed_p",
                                  "Signed -log10(P) x |log2FC|" = "lfc_p"),
                      selected = "signed_p"),
          fluidRow(
            column(6, numericInput("fgsea_min_size", "Min Set Size:", value = 10, min = 1, step = 1)),
            column(6, numericInput("fgsea_max_size", "Max Set Size:", value = 500, min = 2, step = 1))
          ),
          disabled(actionButton("run_fgsea", "Run fgsea", class = "btn-visualize", style = "width: 100%; margin-top: 5px;"))
        ),
        
        div(class = "ui-card",
          h5("clusterProfiler (Gene List)", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          selectInput("cp_filter_mode", "Build Gene List From:",
                      choices = c("P-value + Fold-change Thresholds" = "threshold",
                                  "Top X Upregulated Genes" = "top_up",
                                  "Top X Downregulated Genes" = "top_down"),
                      selected = "threshold"),
          conditionalPanel(
            condition = "input.cp_filter_mode == 'threshold'",
            numericInput("cp_fdr", "Adjusted P-value Threshold:", value = 0.05, min = 0, max = 1, step = 0.01),
            numericInput("cp_lfc", "Absolute log2FC Threshold:", value = 1, min = 0, max = 10, step = 0.1)
          ),
          conditionalPanel(
            condition = "input.cp_filter_mode == 'top_up' || input.cp_filter_mode == 'top_down'",
            numericInput("cp_top_n", "Top X Genes:", value = 100, min = 5, step = 5)
          ),
          disabled(actionButton("run_clusterprofiler", "Run clusterProfiler", class = "btn-visualize", style = "width: 100%; margin-top: 5px;"))
        ),
        
        div(class = "ui-card",
          h5("Visualize Pathways", style = "font-weight: 600; color: #334155; margin-top: 0;"),
          helpText(style = "font-size: 12px; color: #64748b; margin-top: 0;",
                   "Run enrichment first, then choose pathways to plot from the results table."),
          selectInput("enrich_plot_source", "Results to Plot:",
                      choices = c("Select Results" = "",
                                  "fgsea Results" = "fgsea",
                                  "clusterProfiler Results" = "clusterprofiler",
                                  "Both (fgsea + clusterProfiler)" = "both")),
          div(class = "de-top-highlight-row", style = "display: flex; align-items: flex-end; gap: 10px; margin-bottom: 14px;",
            div(style = "flex-shrink: 0; padding-bottom: 2px;",
                checkboxInput("enrich_show_top", "Plot Top X Significant Pathways:", value = TRUE)
            ),
            div(style = "width: 88px; margin-bottom: 0;",
                numericInput("enrich_top_n", label = NULL, value = 10, min = 1, max = 50, step = 1)
            )
          ),
          helpText(style = "margin-bottom: 10px; margin-top: 0; font-weight: 600; color: #475569;",
                   "Manual Pathways to Plot (Optional):"),
          selectizeInput("enrich_manual_pathways", label = NULL, choices = NULL, multiple = TRUE,
                         options = list(placeholder = "Search pathways from results...", maxItems = 30,
                                        plugins = list("remove_button"))),
          selectInput("enrich_plot_type", "Plot Type:",
                      choices = c("Bubble Plot" = "bubble", "Bar Plot" = "bar", "Heatmap" = "heatmap"),
                      selected = "bubble"),
          selectInput("enrich_plot_x", "X-Axis / Bar Value:",
                      choices = c("NES" = "NES", "P-value" = "neg_log10_padj", "Adjusted P-value" = "padj",
                                  "Q-value" = "qvalue", "Gene Count" = "size"),
                      selected = "NES"),
          selectInput("enrich_plot_color", "Color By:",
                      choices = c("Adjusted P-value" = "padj", "Q-value" = "qvalue", "NES" = "NES", "Gene Count" = "size"),
                      selected = "padj"),
          disabled(actionButton("visualize_enrich", "Generate Enrichment Plot", class = "btn-visualize", style = "width: 100%;"))
        ),
        
        hidden(downloadButton("download_fgsea", "Download fgsea Results (.csv)", class = "btn-download")),
        hidden(downloadButton("download_clusterprofiler", "Download clusterProfiler Results (.csv)", class = "btn-download"))
      ),
      mainPanel(
        width = 8,
        uiOutput("enrich_notice_ui"),
        h4("Top Pathway Visualization"),
        div(class = "plot-box", style = "margin-bottom: 28px;", uiOutput("enrich_plot_ui")),
        h4("fgsea Results", style = "margin-top: 40px;"),
        uiOutput("fgsea_table_ui"),
        h4("clusterProfiler Results", style = "margin-top: 40px;"),
        uiOutput("clusterprofiler_table_ui")
      )
    )
  )
}
