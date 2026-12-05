# Color palettes, per-group color maps and significance annotations for plots.

default_palette <- function(n, base = "#4a8c82") {
  if (n <= 0) return(character())
  if (n == 1) return(base)
  base_rgb <- grDevices::col2rgb(base)
  base_hsv <- grDevices::rgb2hsv(base_rgb)
  hues <- (base_hsv[1] + seq_len(n) * 0.618034) %% 1
  sats <- rep(c(0.40, 0.50, 0.60), length.out = n)
  vals <- rep(c(0.95, 0.90, 0.85), length.out = n)
  c(base, grDevices::hsv(hues[-1], sats[-1], vals[-1]))
}
resolve_fill_colors <- function(levels, user_color_map = NULL) {
  levels <- as.character(levels)
  if (!is.null(user_color_map) && length(user_color_map) > 0) {
    pal <- user_color_map[levels]
    missing <- is.na(pal) | pal == ""
    if (any(missing)) {
      auto <- default_palette(sum(missing))
      pal[missing] <- auto
    }
    return(setNames(unname(pal), levels))
  }
  setNames(default_palette(length(levels)), levels)
}
resolve_plot_fill_colors <- function(data, split_cols, combined_col, user_color_maps) {
  levs <- levels(data[[combined_col]])
  if (length(levs) == 0) levs <- sort(unique(as.character(data[[combined_col]])))
  if (is.null(user_color_maps) || length(user_color_maps) == 0) {
    return(setNames(default_palette(length(levs)), levs))
  }
  cols <- vapply(levs, function(lv) {
    row <- data[data[[combined_col]] == lv, , drop = FALSE][1, , drop = FALSE]
    for (sc in split_cols) {
      if (sc %in% names(user_color_maps) && length(user_color_maps[[sc]]) > 0) {
        lev <- as.character(row[[sc]])
        if (!is.na(lev) && nzchar(lev) && lev %in% names(user_color_maps[[sc]])) {
          return(unname(user_color_maps[[sc]][lev]))
        }
      }
    }
    NA_character_
  }, character(1))
  missing <- is.na(cols) | cols == ""
  if (any(missing)) cols[missing] <- default_palette(sum(missing))
  setNames(cols, levs)
}
resolve_group_fill_colors <- function(group_levels, split_col, user_color_maps) {
  if (!is.null(user_color_maps) && split_col %in% names(user_color_maps) && length(user_color_maps[[split_col]]) > 0) {
    return(resolve_fill_colors(group_levels, user_color_maps[[split_col]]))
  }
  resolve_fill_colors(group_levels, NULL)
}
active_color_maps <- function(maps, locked = NULL) {
  if (is.null(maps) || length(maps) == 0) return(list())
  maps
}
color_input_id <- function(col, index) {
  paste0("cmap_", gsub("[^A-Za-z0-9]", "", col), "_", index)
}
native_color_input <- function(inputId, label, value = "#4a8c82") {
  val <- as.character(value)
  if (!grepl("^#", val)) val <- paste0("#", val)
  if (nchar(gsub("#", "", val)) != 6) val <- "#4a8c82"
  div(
    class = "form-group shiny-input-container native-color-group",
    tags$label(class = "control-label", `for` = inputId, label),
    tags$input(
      type = "color",
      id = inputId,
      name = inputId,
      value = val,
      class = "native-color-input",
      style = "width: 100%; height: 44px; border: 1px solid #cbd5e1; border-radius: 8px; cursor: pointer; padding: 2px; background: #fff;"
    )
  )
}
should_annotate_viz_significance <- function(gene, split_by_cols, gene_data, cell_col, stats_res, stats_ctx) {
  if (is.null(stats_res) || is.null(stats_ctx)) return(FALSE)
  if (is.null(split_by_cols) || length(split_by_cols) == 0) return(FALSE)
  if (!(stats_ctx$split_col %in% split_by_cols)) return(FALSE)
  if (is.null(gene_data) || nrow(gene_data) == 0) return(FALSE)
  if (!(stats_ctx$celltype %in% unique(as.character(gene_data[[cell_col]])))) return(FALSE)
  any(
    tolower(stats_res$Feature) == tolower(gene) &
      stats_res$Significant == "Yes" &
      stats_res$Result_Type == "Overall",
    na.rm = TRUE
  )
}
add_viz_significance_annotations <- function(p, gene_data, cell_col, stats_celltype) {
  ct_data <- gene_data[gene_data[[cell_col]] == stats_celltype, , drop = FALSE]
  if (nrow(ct_data) == 0) return(p)
  
  ct_levels <- levels(gene_data[[cell_col]])
  ct_idx <- match(stats_celltype, ct_levels)
  if (is.na(ct_idx)) return(p)
  
  max_y <- max(ct_data$val, na.rm = TRUE)
  min_y <- min(ct_data$val, na.rm = TRUE)
  y_range <- max(max_y - min_y, 1)
  y_bar <- max_y + (y_range * 0.08)
  y_star <- y_bar + (y_range * 0.02)
  
  p +
    annotate("segment", x = ct_idx - 0.35, xend = ct_idx + 0.35, y = y_bar, yend = y_bar, color = "#1e293b", linewidth = 0.6) +
    annotate("text", x = ct_idx, y = y_star, label = "*", size = 6, color = "#1e293b", fontface = "bold")
}
gene_highlight_palette <- function(n) {
  base <- c("#4a8c82", "#0891b2", "#8b5cf6", "#f59e0b", "#ef4444", "#ec4899",
            "#14b8a6", "#6366f1", "#84cc16", "#f97316", "#0ea5e9", "#a855f7")
  if (n <= 0) return(character(0))
  if (n <= length(base)) return(base[seq_len(n)])
  c(base, default_palette(n - length(base)))
}
