# UI for the "Machine Learning" tab.
# Binary classifiers on genes + optional covariates

machine_learning_tab_ui <- function() {
  tabPanel("Machine Learning", value = "tab_ml",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Machine Learning"),
          actionButton("reset_ml", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "section-desc", "Train a binary classifier on selected genes and optional metadata covariates."),
        
        div(class = "ui-card",
          selectInput("ml_group_col", "Group / Outcome Column:", choices = NULL),
          radioButtons(
            "ml_comparison", "Comparison Mode:",
            choices = c("Compare Two Groups" = "two_group", "One Group vs. All Others" = "one_vs_all"),
            selected = "two_group"
          ),
          selectInput("ml_positive_class", "Positive Class:", choices = NULL),
          conditionalPanel(
            condition = "input.ml_comparison == 'two_group'",
            selectInput("ml_negative_class", "Comparison Class:", choices = NULL)
          ),
          selectInput(
            "ml_model", "Model:",
            choices = c(
              "Logistic Regression" = "logistic",
              "Random Forest" = "rf",
              "Support Vector Machine" = "svm",
              "k-Nearest Neighbors" = "knn",
              "Naive Bayes" = "bayes"
            )
          ),
          selectizeInput(
            "ml_covariates", "Optional Covariates:", choices = NULL, multiple = TRUE,
            options = list(placeholder = "Age, sex, batch...", plugins = list("remove_button"))
          ),
          numericInput("ml_train_fraction", "Training Fraction:", value = 0.7, min = 0.5, max = 0.9, step = 0.05)
        ),
        
        div(class = "ui-card",
          selectizeInput(
            "ml_genes", "Genes for Classification (max 50):", choices = NULL, multiple = TRUE,
            options = list(placeholder = "Search genes...", maxItems = 50, plugins = list("remove_button"))
          ),
          div(style = "display: flex; gap: 10px; margin: 12px 0;",
              actionButton("sync_genes_ml", "Sync Genes", class = "btn-sync", style = "margin: 0;"),
              actionButton("clear_ml_genes", "Clear All", class = "btn-reset", style = "margin: 0; width: 100%;")
          ),
          fileInput("ml_gene_upload", "Or bulk upload a Gene List (.csv)", accept = c(".csv", ".txt")),
          uiOutput("ml_validation_msg")
        ),
        
        disabled(actionButton("run_ml", "Run Machine Learning Analysis", class = "btn-visualize", style = "width: 100%;"))
      ),
      mainPanel(
        width = 8,
        h4("Model Performance"),
        div(class = "plot-box", style = "margin-bottom: 24px;", uiOutput("ml_metrics_ui")),
        div(class = "plot-box", style = "margin-bottom: 24px;",
          div(class = "flex-header",
            h4("Confusion Matrix"),
            div(style = "width: 140px; margin-bottom: 0;",
              numericInput("ml_threshold", "Classification Threshold:", value = 0.5, min = 0.05, max = 0.95, step = 0.05)
            )
          ),
          uiOutput("ml_confusion_ui")
        ),
        h4("Variable Information", style = "margin-top: 40px;"),
        uiOutput("ml_variables_ui")
      )
    )
  )
}
