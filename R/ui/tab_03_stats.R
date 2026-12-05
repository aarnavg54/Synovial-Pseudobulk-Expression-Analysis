# UI for the "Stats" tab.
# Feature-wise statistical tests

stats_tab_ui <- function() {
  tabPanel("Stats", value = "tab_stats",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Stats"),
          actionButton("reset_stats", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Run feature-wise tests on selected genes within one cell type."),
        
        div(class = "ui-card",
          checkboxInput("stats_normalize", tags$span(style="font-weight: 600; color: #334155;", "Normalize Data (Calculate CPM)"), value = TRUE),
          selectInput("stats_celltype", "Target Cell Type:", choices = NULL),
          selectInput("stats_split_by", "Compare Groups By:", choices = NULL),
          selectInput("choose_test", "Statistical Test:", 
                      choices = c("Select Analysis Method" = "",
                                  "t-test (Parametric, 2 groups)" = "ttest", 
                                  "Mann-Whitney (Non-parametric, 2 groups)" = "mannw", 
                                  "ANOVA (Parametric, 3+ groups)" = "anova",
                                  "Kruskal-Wallis (Non-parametric, 3+ groups)" = "kruskal")),
          uiOutput("stats_validation_msg"),
          uiOutput("test_description"),
          conditionalPanel(
            condition = "input.choose_test == 'ttest'",
            uiOutput("ttest_alt_ui"),
            radioButtons("ttest_var_equal", "Variance Assumption:",
                         choices = c("Equal variances" = "TRUE", "Unequal variances / Welch's t-test" = "FALSE"),
                         selected = "FALSE")
          ),
          conditionalPanel(
            condition = "input.choose_test == 'anova' || input.choose_test == 'kruskal'",
            checkboxInput("run_posthoc", "Include Post-Hoc Tests (Tukey / Pairwise)", value = TRUE)
          ),
          selectInput("p_adjust_method", "Multiple Testing Correction:",
                      choices = c("None" = "none", "FDR (Benjamini-Hochberg)" = "BH", "FWER (Bonferroni)" = "bonferroni")),
          numericInput("p_cutoff", "Adjusted P-Value Threshold:", value = 0.05, min = 0, max = 1, step = 0.01),
          selectizeInput("stats_genes", "Genes to Compare (max 100):", choices = NULL, multiple = TRUE,
                         options = list(placeholder = "Search genes...", maxItems = 100, plugins = list('remove_button'))),
          div(style = "display: flex; gap: 10px; margin: 12px 0;",
              actionButton("sync_genes_stats", "Sync Genes", class = "btn-sync", style="margin: 0;"),
              actionButton("clear_stats_genes", "Clear All", class = "btn-reset", style="margin: 0; width: 100%;")
          ),
          fileInput("stats_gene_upload", "Or bulk upload a Gene List (.csv)", accept = c(".csv", ".txt"))
        ),
        
        disabled(actionButton("run_stats_btn", "Run Statistical Tests", class = "btn-visualize", style = "width: 100%; margin-bottom: 10px;")),
        disabled(actionButton("visualize_stats", "Visualize Significant Results", class = "btn-accent", style = "width: 100%; margin-bottom: 10px;")),
        hidden(downloadButton("download_stats", "Download Results (.csv)", class = "btn-download"))
      ),
      mainPanel(
        width = 8,
        uiOutput("stats_plots_header"),
        h4("Feature-Wise Statistical Analysis"),
        uiOutput("stats_ui")
      )
    )
  )
}
