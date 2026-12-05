# Expression / metadata cleaning, CPM normalisation, expression-matrix building, gene-list CSV upload.

clean_colnames <- function(nms) {
  gsub("[^a-z0-9]", "", tolower(nms))
}
add_regex_id <- function(meta, sample_col, cell_col, dataset_colnames_clean) {
  clean_sample <- clean_colnames(as.character(meta[[sample_col]]))
  clean_cell <- clean_colnames(as.character(meta[[cell_col]]))
  combo1 <- paste0(clean_sample, clean_cell)
  combo2 <- paste0(clean_cell, clean_sample)
  meta$regex_id <- ifelse(combo1 %in% dataset_colnames_clean, combo1,
                           ifelse(combo2 %in% dataset_colnames_clean, combo2, NA))
  meta
}
slim_metadata <- function(meta, keep_cols) {
  keep_cols <- unique(c("regex_id", keep_cols))
  keep_cols <- intersect(keep_cols, colnames(meta))
  meta[, keep_cols, drop = FALSE]
}
compute_lib_sizes <- function(df, gene_col_index) {
  mat <- as.matrix(df[, -gene_col_index, drop = FALSE])
  storage.mode(mat) <- "numeric"
  mat[is.na(mat)] <- 0
  setNames(colSums(mat, na.rm = TRUE), colnames(mat))
}
cpm_normalize_expr <- function(expr_df, lib_sizes) {
  value_cols <- setdiff(colnames(expr_df), "Gene")
  for (col in value_cols) {
    # Safety Check: Ensure the column name actually exists in the library sizes vector
    if (col %in% names(lib_sizes)) {
      ls <- lib_sizes[[col]]
      if (!is.null(ls) && !is.na(ls) && ls > 0) {
        expr_df[[col]] <- (as.numeric(expr_df[[col]]) / ls) * 1e6
      }
    }
  }
  expr_df
}
build_expression_matrix <- function(df) {
  clean_names <- clean_colnames(colnames(df))
  gene_idx <- which(clean_names %in% c("gene", "genes"))[1]
  if (is.na(gene_idx)) {
    stop("Could not find a Gene column in the expression dataset.", call. = FALSE)
  }
  gene_ids <- as.character(df[[gene_idx]])
  dup <- duplicated(gene_ids)
  if (any(dup)) {
    df <- df[!dup, , drop = FALSE]
    gene_ids <- gene_ids[!dup]
  }
  mat <- as.matrix(df[, -gene_idx, drop = FALSE])
  colnames(mat) <- clean_names[-gene_idx]
  rownames(mat) <- gene_ids
  storage.mode(mat) <- "numeric"
  mat[is.na(mat)] <- 0
  mat
}
read_gene_list_csv <- function(path) {
  df_hdr <- tryCatch(
    read.csv(path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, comment.char = ""),
    error = function(e) NULL
  )
  if (!is.null(df_hdr) && ncol(df_hdr) >= 1 && nrow(df_hdr) > 0) {
    genes <- unique(trimws(as.character(df_hdr[[1]])))
    genes <- genes[nzchar(genes)]
    genes <- genes[!tolower(genes) %in% c("gene", "genes", "symbol", "gene_symbol", "gene_id", "id", "x")]
    if (length(genes) > 0) return(genes)
  }
  
  df <- tryCatch(
    read.csv(path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE, comment.char = ""),
    error = function(e) NULL
  )
  if (is.null(df) || ncol(df) < 1) return(character())
  
  genes <- unique(trimws(as.character(df[[1]])))
  genes <- genes[nzchar(genes)]
  genes <- genes[!tolower(genes) %in% c("gene", "genes", "symbol", "gene_symbol", "gene_id", "id", "x")]
  genes
}
add_uploaded_genes <- function(uploaded, available, current_selected, max_genes = Inf, context_label = "genes") {
  if (length(uploaded) == 0) {
    showNotification(paste0("No genes found in file. Use one gene per row, with or without a header row (e.g. 'Gene')."), type = "error", duration = 8)
    return(current_selected)
  }
  
  matched <- match_genes_to_dataset(uploaded, available)
  skipped_display <- uploaded[!tolower(uploaded) %in% tolower(matched)]
  
  if (length(matched) == 0) {
    showNotification(paste0("None of the uploaded ", context_label, " matched your dataset and were skipped."), type = "error", duration = 8)
    return(current_selected)
  }
  
  merged <- unique(c(current_selected, matched))
  if (is.finite(max_genes) && length(merged) > max_genes) {
    showNotification(paste0("Maximum of ", max_genes, " ", context_label, " allowed. Extra genes removed."), type = "warning", duration = 8)
    merged <- merged[seq_len(max_genes)]
  }
  
  msg <- paste0("Added ", length(matched), " ", context_label, " from file.")
  if (length(skipped_display) > 0) {
    preview <- paste(head(skipped_display, 8), collapse = ", ")
    if (length(skipped_display) > 8) preview <- paste0(preview, ", ...")
    msg <- paste0(msg, " Skipped ", length(skipped_display), " not found in dataset: ", preview)
    showNotification(msg, type = "warning", duration = 10)
  } else {
    showNotification(msg, type = "message")
  }
  
  merged
}
