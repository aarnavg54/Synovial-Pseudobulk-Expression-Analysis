# Page header: title, "Download All Progress" button, "Universal Reset" button and the app logo.

app_header_ui <- function() {
  div(style = "position: relative; min-height: 90px;",
      titlePanel("Pseudobulk Expression Analysis"),
      div(class = "header-actions", style = "position: absolute; right: 15px; top: 8px;",
          div(class = "header-actions-buttons",
              downloadButton("download_all_progress", "Download All Progress", class = "btn-progress"),
              actionButton("universal_reset", "🚨 Universal Reset", class = "btn-sm",
                           style = "background-color: #4a8c82; color: white; border: none; font-weight: bold; padding: 8px 16px; border-radius: 6px;")
          ),
          tags$div(
            class = "header-logo",
            HTML('
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 120 120" role="img" aria-label="App logo">
  <!-- medical cross outline -->
  <path d="M48 14h24c4 0 7 3 7 7v20h20c4 0 7 3 7 7v24c0 4-3 7-7 7H79v20c0 4-3 7-7 7H48c-4 0-7-3-7-7V79H21c-4 0-7-3-7-7V48c0-4 3-7 7-7h20V21c0-4 3-7 7-7z"
        fill="none" stroke="#4a8c82" stroke-width="7" stroke-linejoin="round"/>
  <!-- bar chart -->
  <rect x="46" y="62" width="8" height="18" rx="2" fill="#94cbbf"/>
  <rect x="56" y="50" width="8" height="30" rx="2" fill="#4a8c82"/>
  <rect x="66" y="38" width="8" height="42" rx="2" fill="#2d6a63"/>
  <!-- DNA helix (simplified) -->
  <path d="M38 86 C48 70, 72 50, 82 34" fill="none" stroke="#245851" stroke-width="3.2" stroke-linecap="round"/>
  <path d="M42 90 C56 72, 64 48, 78 30" fill="none" stroke="#245851" stroke-width="3.2" stroke-linecap="round"/>
  <line x1="44" y1="78" x2="52" y2="72" stroke="#3b736b" stroke-width="2" stroke-linecap="round"/>
  <line x1="52" y1="64" x2="62" y2="58" stroke="#3b736b" stroke-width="2" stroke-linecap="round"/>
  <line x1="60" y1="50" x2="70" y2="44" stroke="#3b736b" stroke-width="2" stroke-linecap="round"/>
  <line x1="68" y1="38" x2="76" y2="34" stroke="#3b736b" stroke-width="2" stroke-linecap="round"/>
  <!-- network nodes -->
  <circle cx="28" cy="30" r="5" fill="#4a8c82"/>
  <circle cx="92" cy="28" r="5" fill="#0891b2"/>
  <circle cx="96" cy="78" r="5" fill="#4a8c82"/>
  <circle cx="26" cy="88" r="5" fill="#0891b2"/>
  <line x1="32" y1="34" x2="44" y2="44" stroke="#94cbbf" stroke-width="1.8"/>
  <line x1="88" y1="32" x2="78" y2="42" stroke="#94cbbf" stroke-width="1.8"/>
  <line x1="92" y1="74" x2="80" y2="68" stroke="#94cbbf" stroke-width="1.8"/>
  <line x1="30" y1="84" x2="42" y2="76" stroke="#94cbbf" stroke-width="1.8"/>
</svg>')
          )
      )
  )
}
