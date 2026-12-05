# "Download All Progress" zip builder.

build_progress_zip <- function(stats_res, de_res, gsva_res, fgsea_res, cp_res, ml_res = NULL, plots = list()) {
  tmp <- tempdir()
  paths <- character()
  
  if (!is.null(stats_res)) {
    p <- file.path(tmp, "01_statistical_analysis.csv")
    write.csv(stats_res, p, row.names = FALSE)
    paths <- c(paths, p)
  }
  if (!is.null(de_res)) {
    p <- file.path(tmp, "02_differential_expression.csv")
    write.csv(de_res$df, p, row.names = FALSE, na = "")
    paths <- c(paths, p)
  }
  if (!is.null(gsva_res)) {
    p <- file.path(tmp, "03_gsva_scores.csv")
    write.csv(gsva_res$long, p, row.names = FALSE)
    paths <- c(paths, p)
  }
  if (!is.null(fgsea_res)) {
    p <- file.path(tmp, "04_fgsea_results.csv")
    df <- fgsea_res$df
    if ("leadingEdge" %in% names(df)) {
      df$leadingEdge <- vapply(df$leadingEdge, function(x) paste(x, collapse = ", "), character(1))
    }
    write.csv(df, p, row.names = FALSE)
    paths <- c(paths, p)
  }
  if (!is.null(cp_res)) {
    p <- file.path(tmp, "05_clusterprofiler_results.csv")
    write.csv(cp_res$df, p, row.names = FALSE)
    paths <- c(paths, p)
  }
  if (!is.null(ml_res)) {
    p <- file.path(tmp, "06_ml_variable_information.csv")
    write.csv(ml_res$variables, p, row.names = FALSE)
    paths <- c(paths, p)
  }
  
  if (length(plots) > 0) {
    plot_dir <- file.path(tmp, "plots")
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
    idx <- 1L
    for (nm in names(plots)) {
      plot_obj <- plots[[nm]]
      if (is.null(plot_obj)) next
      safe_name <- gsub("[^a-zA-Z0-9_\\-]", "_", nm)
      png_path <- file.path(plot_dir, sprintf("%02d_%s.png", idx, safe_name))
      idx <- idx + 1L
      tryCatch(
        ggplot2::ggsave(png_path, plot = plot_obj, width = 10, height = 7, dpi = 150, bg = "white"),
        error = function(e) NULL
      )
      if (file.exists(png_path)) paths <- c(paths, png_path)
    }
  }
  
  if (length(paths) == 0) return(NULL)
  zipf <- tempfile(fileext = ".zip")
  utils::zip(zipf, paths, flags = "-j")
  zipf
}
