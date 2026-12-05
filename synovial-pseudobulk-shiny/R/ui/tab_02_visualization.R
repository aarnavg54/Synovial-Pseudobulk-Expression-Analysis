# UI for the "Visualization" tab.
# Gene expression box/jitter plots across cell types & metadata groups

visualization_tab_ui <- function() {
  tabPanel("Visualization", value = "tab_plots",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Visualization"),
          actionButton("reset_plots", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Plot selected genes across cell types and metadata groups."),
        
        div(class = "ui-card",
          div(style = "margin-bottom: 12px;",
            checkboxInput("normalize", tags$span(style="font-weight: 600; color: #334155;", "Normalize Data (Calculate CPM)"), value = TRUE)
          ),
          selectizeInput("split_by", "Color & Split Plot By (up to 3):", choices = NULL, multiple = TRUE, options = list(maxItems = 3, plugins = list('remove_button'))),
          checkboxGroupInput("cell_types", "Cell Types to Include:", choices = NULL),
          
          selectizeInput("gene_input", "Genes to Visualize (max 15):", choices = NULL, multiple = TRUE, options = list(placeholder = "Search genes...", plugins = list('remove_button'))),
          
          div(style = "display: flex; gap: 10px; margin: 12px 0;",
              actionButton("sync_genes_plots", "Sync Genes", class = "btn-sync", style="margin: 0;"),
              actionButton("clear_plots_genes", "Clear All", class = "btn-reset", style="margin: 0; width: 100%;")
          ),
          fileInput("gene_upload", "Or bulk upload a Gene List (.csv)", accept = c(".csv", ".txt")),
          
          disabled(actionButton("visualize", "Generate Plot", class = "btn-visualize"))
        )
      ),
      mainPanel(
        width = 8,
        h4("Gene Expression Visualization"),
        div(class = "plot-box", uiOutput("dynamic_plot_ui"))
      )
    )
  )
}
