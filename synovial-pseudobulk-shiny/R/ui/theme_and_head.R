# Theme + <head> assets for the app.
# CSS lives in www/styles.css and the custom color-input binding in www/native-color-input.js.

app_theme <- function() {
  bs_theme(
    bg = "#fcfcfc", 
    fg = "#333333", 
    primary = "#4a8c82", 
    base_font = font_collection("-apple-system", "BlinkMacSystemFont", "Segoe UI", "Inter", "sans-serif"),
    heading_font = font_collection("-apple-system", "BlinkMacSystemFont", "Segoe UI", "Inter", "sans-serif")
  )
}

app_head <- function() {
  tags$head(
    tags$link(rel = "stylesheet", type = "text/css", href = "styles.css"),
    tags$script(src = "native-color-input.js")
  )
}
