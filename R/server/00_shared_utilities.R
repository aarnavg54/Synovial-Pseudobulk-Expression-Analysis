# SERVER module — Shared utilities (MSigDB cache, loading modal, lock state)
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).


# ---------------------------------------------------------------------------
# SERVER — Shared utilities (MSigDB cache, loading modal, lock state)
# ---------------------------------------------------------------------------
bundled_msigdb_catalogs <- reactiveVal(NULL)

get_bundled_msigdb_catalogs_cached <- function() {
  if (is.null(bundled_msigdb_catalogs())) {
    catalogs <- tryCatch(
      load_bundled_msigdb_catalogs(),
      error = function(e) {
        showNotification(paste("Could not load bundled MSigDB catalogs:", conditionMessage(e)), type = "error", duration = NULL)
        list()
      }
    )
    bundled_msigdb_catalogs(catalogs)
  }
  bundled_msigdb_catalogs()
}

apply_msigdb_collection <- function(collection_label, catalog_store, input_id = NULL) {
  catalogs <- get_bundled_msigdb_catalogs_cached()
  if (!nzchar(collection_label) || length(catalogs) == 0) {
    catalog_store(NULL)
    if (!is.null(input_id)) {
      updateSelectizeInput(session, input_id, choices = character(0), selected = character(0), server = TRUE)
    }
    return(invisible(NULL))
  }
  
  catalog <- tryCatch(
    get_bundled_msigdb_catalog(collection_label, catalogs),
    error = function(e) {
      showNotification(paste("Could not read bundled catalog:", conditionMessage(e)), type = "error", duration = 8)
      NULL
    }
  )
  if (is.null(catalog)) return(invisible(NULL))
  
  catalog_store(catalog)
  if (!is.null(input_id)) {
    set_names <- sort(unique(catalog$gs_name))
    updateSelectizeInput(session, input_id, choices = set_names, selected = character(0), server = TRUE)
  }
  invisible(catalog)
}

show_loading_modal <- function(msg = "Processing...") {
  showModal(modalDialog(
    title = NULL,
    footer = NULL,
    easyClose = FALSE,
    fade = FALSE,
    tags$div(style = "text-align: center; padding: 40px 20px;",
             tags$div(class = "custom-spinner",
                      tags$div(id = "loading_pct", class = "spinner-pct", "0%")
             ),
             tags$h4(msg, style = "margin-top: 25px; color: #4a8c82; font-weight: 600;"),
             tags$script(HTML("
               (function() {
                 if (window._loadingPctTimer) clearInterval(window._loadingPctTimer);
                 var pct = 0;
                 var el = document.getElementById('loading_pct');
                 window._loadingPctTimer = setInterval(function() {
                   if (!el) return;
                   if (pct < 90) {
                     pct += Math.max(1, Math.round(Math.random() * 7));
                     if (pct > 90) pct = 90;
                     el.textContent = pct + '%';
                   }
                 }, 450);
               })();
             "))
    )
  ))
}

stop_loading_modal <- function() {
  shinyjs::runjs("
    if (window._loadingPctTimer) clearInterval(window._loadingPctTimer);
    var el = document.getElementById('loading_pct');
    if (el) el.textContent = '100%';
  ")
  removeModal()
}

# validate() inside observeEvent() fails silently (nothing is shown to the user).
# validate_notify() behaves the same way but also surfaces the message as a notification.
validate_notify <- function(...) {
  err <- tryCatch({
    shiny::validate(...)
    NULL
  }, shiny.silent.error = function(e) e)
  if (!is.null(err)) {
    msg <- conditionMessage(err)
    if (nzchar(msg)) showNotification(msg, type = "error", duration = 10)
    req(FALSE)
  }
  invisible(TRUE)
}
