# General helpers: lazy package check, NULL-safe default operator, memory diagnostics.

ensure_pkg <- function(pkg, bioc = FALSE) {
  if (requireNamespace(pkg, quietly = TRUE)) return(invisible(TRUE))
  install_cmd <- if (isTRUE(bioc)) {
    paste0("BiocManager::install('", pkg, "')")
  } else {
    paste0("install.packages('", pkg, "')")
  }
  stop(paste0("Required package '", pkg, "' is not installed. Run: ", install_cmd), call. = FALSE)
}
# Null/empty-safe default operator (used to guard inputs that may be NULL before the UI is populated).
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
free_memory <- function() {
  invisible(gc(verbose = FALSE))
}
get_process_memory_mb <- function() {
  rss <- tryCatch({
    if (file.exists("/proc/self/status")) {
      st <- readLines("/proc/self/status", warn = FALSE)
      line <- st[grep("^VmRSS:", st)]
      if (length(line)) return(as.numeric(gsub("[^0-9]", "", line)) / 1024)
    }
    out <- suppressWarnings(system2("ps", c("-o", "rss=", "-p", Sys.getpid()), stdout = TRUE, stderr = FALSE))
    if (length(out) && nzchar(out[1])) return(as.numeric(trimws(out[1])) / 1024)
    NA_real_
  }, error = function(e) NA_real_)
  if (!is.na(rss)) return(rss)
  sum(gc()[, 2])
}
diagnose_memory_usage <- function(
    dataset_obj, metadata_obj, stats_obj, de_obj, gsva_obj, fgsea_obj, cp_obj, ml_obj
) {
  parts <- list()
  add_part <- function(label, obj) {
    if (!is.null(obj)) {
      parts[[label]] <<- as.numeric(object.size(obj) / 1024^2)
    }
  }
  add_part("Expression dataset (uploaded CSV in memory)", dataset_obj)
  add_part("Metadata (uploaded CSV in memory)", metadata_obj)
  add_part("Statistical analysis results", stats_obj)
  add_part("Differential expression (DESeq2) results", de_obj)
  add_part("GSVA pathway scores", gsva_obj)
  add_part("fgsea enrichment results", fgsea_obj)
  add_part("clusterProfiler enrichment results", cp_obj)
  add_part("Machine learning model output", ml_obj)
  parts
}
format_memory_warning <- function(total_mb, breakdown, limit_mb = 1024) {
  top <- breakdown[order(unlist(breakdown), decreasing = TRUE)]
  top <- top[unlist(top) > 1]
  detail <- if (length(top) > 0) {
    paste0(
      " Largest in-memory objects: ",
      paste(sprintf("%s (~%.0f MB)", names(top), unlist(top)), collapse = "; "),
      "."
    )
  } else {
    " Large objects may include loaded packages (DESeq2, GSVA, plotly) and cached plots."
  }
  paste0(
    "Memory usage is approximately ", round(total_mb), " MB of the ", limit_mb,
    " MB ShinyApps.io free-tier limit.", detail,
    " Use Universal Reset or reset individual tabs to free memory before the app crashes."
  )
}
