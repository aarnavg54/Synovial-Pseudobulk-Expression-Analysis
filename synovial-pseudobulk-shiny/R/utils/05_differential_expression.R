# Differential expression helpers: ranked-gene vectors and paired-design checks.

build_de_rank_vector <- function(de_df, method = "signed_p") {
  p <- pmax(de_df$pvalue, .Machine$double.xmin)
  fc <- de_df$log2FoldChange
  
  stats <- switch(method,
    pvalue = -log10(p),
    signed_p = sign(fc) * -log10(p),
    lfc_p = sign(fc) * -log10(p) * abs(fc),
    stop("Unknown ranking method.", call. = FALSE)
  )
  
  names(stats) <- de_df$Gene
  stats <- stats[!is.na(stats) & !is.na(names(stats)) & nzchar(names(stats))]
  stats <- stats[order(stats, decreasing = TRUE)]
  stats
}
evaluate_de_pairing <- function(meta_ct, group, reference, target, use_pairing, pair_factor, design_factor) {
  n <- nrow(meta_ct)
  if (!isTRUE(use_pairing)) {
    return(list(ok = TRUE, error = NULL, warnings = character(0), keep_idx = rep(TRUE, n), n_pairs = NA_integer_))
  }
  
  if (is.null(pair_factor) || !nzchar(pair_factor)) {
    return(list(
      ok = FALSE,
      error = "Select a metadata column to pair samples by.",
      warnings = character(0),
      keep_idx = rep(TRUE, n),
      n_pairs = 0L
    ))
  }
  
  if (identical(pair_factor, design_factor)) {
    return(list(
      ok = FALSE,
      error = "The pairing column cannot be the same as the design factor you are comparing.",
      warnings = character(0),
      keep_idx = rep(TRUE, n),
      n_pairs = 0L
    ))
  }
  
  pair_vals <- trimws(as.character(meta_ct[[pair_factor]]))
  if (any(is.na(pair_vals) | !nzchar(pair_vals))) {
    return(list(
      ok = FALSE,
      error = paste0("The '", pair_factor, "' column contains missing values for some samples in this cell type."),
      warnings = character(0),
      keep_idx = rep(TRUE, n),
      n_pairs = 0L
    ))
  }
  
  tab <- table(pair_vals, group)
  if (!all(c(reference, target) %in% colnames(tab))) {
    return(list(
      ok = FALSE,
      error = "Both comparison groups must be present for paired analysis.",
      warnings = character(0),
      keep_idx = rep(TRUE, n),
      n_pairs = 0L
    ))
  }
  
  paired_ids <- rownames(tab)[tab[, reference] > 0 & tab[, target] > 0]
  n_pairs <- length(paired_ids)
  
  warnings <- character(0)
  if (n_pairs == 0) {
    return(list(
      ok = FALSE,
      error = paste0(
        "No subjects have samples in both '", reference, "' and '", target,
        "' when paired by '", pair_factor, "'."
      ),
      warnings = character(0),
      keep_idx = rep(FALSE, n),
      n_pairs = 0L
    ))
  }
  
  if (n_pairs < 2) {
    return(list(
      ok = FALSE,
      error = paste0(
        "Paired DESeq2 requires at least 2 subjects with data in both groups. Only ",
        n_pairs, " paired subject found."
      ),
      warnings = character(0),
      keep_idx = pair_vals %in% paired_ids,
      n_pairs = n_pairs
    ))
  }
  
  keep_idx <- pair_vals %in% paired_ids
  n_excluded <- sum(!keep_idx)
  if (n_excluded > 0) {
    warnings <- c(
      warnings,
      paste0(n_excluded, " sample(s) will be excluded because they do not have a matching pair in the other group.")
    )
  }
  
  if (any(tab[paired_ids, reference] > 1 | tab[paired_ids, target] > 1, na.rm = TRUE)) {
    warnings <- c(
      warnings,
      "Some paired subjects have multiple samples in the same group. All will be included in the paired model."
    )
  }
  
  kept_group <- group[keep_idx]
  group_counts <- table(kept_group)
  if (any(group_counts[c(reference, target)] < 2)) {
    return(list(
      ok = FALSE,
      error = "After pairing, each group must still contain at least 2 samples for DESeq2.",
      warnings = warnings,
      keep_idx = keep_idx,
      n_pairs = n_pairs
    ))
  }
  
  list(ok = TRUE, error = NULL, warnings = warnings, keep_idx = keep_idx, n_pairs = n_pairs)
}
get_de_pair_column_choices <- function(all_meta_cols, cell_col) {
  pseudo_cols <- grep("(?i)pseudobulk|celltype_sample|sample_cell", all_meta_cols, value = TRUE)
  sort(setdiff(all_meta_cols, c(cell_col, pseudo_cols, "regex_id")))
}
