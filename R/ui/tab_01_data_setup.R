# UI for the "Data Setup" tab.
# Upload expression + metadata, lock columns, optional group colors

data_setup_tab_ui <- function() {
  tabPanel("Data Setup", value = "tab_setup",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "flex-header",
          h4("Data Setup"),
          actionButton("reset_setup", "🔄 Reset Tab", class = "btn-reset")
        ),
        p(class = "setup-intro",
          "Upload both CSV files, confirm the Sample ID and Cell Type columns, then click Lock & Load Data."),
        
        fileInput("dataset", "Expression Dataset (.csv)", accept=".csv"),
        fileInput("metadata", "Metadata (.csv)", accept=".csv"),
        
        uiOutput("setup_selectors"),
        
        disabled(actionButton("analyze", "Lock & Load Data", class = "btn-primary", style="width: 100%;"))
      ),
      mainPanel(
        width = 8,
        h4("Dataset Summary"),
        div(class = "summary-box", textOutput("summary")),
        div(id = "color_panel_block", class = "color-panel color-panel-disabled",
          uiOutput("color_panel_lock_msg"),
          div(class = "color-panel-header",
            tags$div(
              tags$strong("Optional Group Colors", style = "font-size: 15px; color: #334155;"),
              tags$p(class = "section-desc", style = "margin-top: 4px;",
                     "Colors auto-save for each metadata column separately. Switch columns freely (e.g. treatment, then response_status). Lock when finished.")
            ),
            div(class = "color-panel-actions",
                actionButton("lock_colors", "Lock Colors", class = "btn-sync", style = "margin: 0; width: auto;"),
                actionButton("reset_colors", "Reset Colors", class = "btn-reset", style = "margin: 0;"))
          ),
          selectInput("color_map_column", "Color Map Column:", choices = c("Select a column..." = "")),
          uiOutput("color_map_ui")
        )
      )
    )
  )
}
