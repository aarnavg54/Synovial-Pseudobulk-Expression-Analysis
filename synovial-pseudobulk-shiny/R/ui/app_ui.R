# Assembles the full UI: theme, assets, header and one tab per analysis module.

ui <- fluidPage(
  useShinyjs(),
  theme = app_theme(),
  app_head(),
  app_header_ui(),

  tabsetPanel(id = "main_tabs",
    data_setup_tab_ui(),
    visualization_tab_ui(),
    stats_tab_ui(),
    differential_expression_tab_ui(),
    pathway_enrichment_tab_ui(),
    gsva_tab_ui(),
    machine_learning_tab_ui()
  )
)
