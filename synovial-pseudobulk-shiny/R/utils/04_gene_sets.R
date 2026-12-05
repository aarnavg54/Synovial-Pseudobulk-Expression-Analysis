# MSigDB catalogs, user-uploaded gene sets, gene matching and enrichment-table display.

MSIGDB_COLLECTION_CHOICES <- c(
  "Hallmark",
  "GO: Biological Process",
  "GO: Molecular Function",
  "GO: Cellular Component"
)
load_bundled_msigdb_catalogs <- function() {
  path <- file.path(getwd(), "data", "msigdb_catalogs.rds")
  if (!file.exists(path)) {
    stop(
      "Bundled MSigDB catalogs not found. Expected data/msigdb_catalogs.rds in the app directory.",
      call. = FALSE
    )
  }
  readRDS(path)
}
get_bundled_msigdb_catalog <- function(collection_label, catalogs) {
  catalog <- catalogs[[collection_label]]
  if (is.null(catalog)) {
    stop("Unknown MSigDB collection: ", collection_label, call. = FALSE)
  }
  catalog
}
catalog_to_gene_sets <- function(catalog) {
  if (is.null(catalog) || nrow(catalog) == 0) return(list())
  split_sets <- split(catalog$gene_symbol, catalog$gs_name)
  lapply(split_sets, function(genes) unique(genes[nzchar(genes)]))
}
enrichment_pathway_names <- function(df, analysis_type = "fgsea") {
  if (is.null(df) || nrow(df) == 0) return(character())
  if (analysis_type == "fgsea") {
    if ("pathway" %in% names(df)) return(as.character(df$pathway))
    if ("Pathway" %in% names(df)) return(as.character(df$Pathway))
  } else {
    if ("ID" %in% names(df)) return(as.character(df$ID))
    if ("Description" %in% names(df)) return(as.character(df$Description))
    if ("pathway" %in% names(df)) return(as.character(df$pathway))
  }
  character()
}
parse_gene_set_upload <- function(path, original_name) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0) return(list())
  
  if (any(grepl("\t", lines))) {
    parsed <- lapply(lines, function(line) {
      parts <- strsplit(line, "\t")[[1]]
      set_name <- parts[1]
      genes <- parts[-c(1, 2)]
      genes <- genes[nzchar(genes)]
      if (length(genes) == 0) return(NULL)
      list(name = set_name, genes = unique(genes))
    })
    parsed <- parsed[!vapply(parsed, is.null, logical(1))]
    return(setNames(
      lapply(parsed, `[[`, "genes"),
      vapply(parsed, `[[`, "", "name")
    ))
  }
  
  df <- tryCatch(
    read.csv(path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || ncol(df) == 0) return(list())
  
  if (ncol(df) >= 2) {
    set_col <- as.character(df[[1]])
    gene_col <- as.character(df[[2]])
    valid <- nzchar(set_col) & nzchar(gene_col)
    split_df <- split(gene_col[valid], set_col[valid])
    return(lapply(split_df, function(g) unique(g[nzchar(g)])))
  }
  
  genes <- unique(as.character(df[[1]]))
  genes <- genes[nzchar(genes)]
  if (length(genes) == 0) return(list())
  set_name <- tools::file_path_sans_ext(basename(original_name))
  setNames(list(genes), set_name)
}
match_genes_to_dataset <- function(genes, dataset_genes) {
  matched <- dataset_genes[match(tolower(genes), tolower(dataset_genes))]
  matched <- matched[!is.na(matched)]
  unique(matched)
}
filter_gene_sets_for_dataset <- function(gene_sets, dataset_genes, min_size = 1) {
  matched <- lapply(gene_sets, match_genes_to_dataset, dataset_genes = dataset_genes)
  sizes <- vapply(matched, length, integer(1))
  
  kept <- matched[sizes >= min_size]
  skipped_small <- names(matched)[sizes > 0 & sizes < min_size]
  skipped_empty <- names(matched)[sizes == 0]
  
  list(
    sets = kept,
    skipped_small = skipped_small,
    skipped_empty = skipped_empty,
    overlap_counts = sizes[names(kept)]
  )
}
prepare_enrichment_display <- function(df, analysis_type = "fgsea") {
  out <- as.data.frame(df, stringsAsFactors = FALSE)
  if (analysis_type == "fgsea") {
    if (!"pathway" %in% names(out) && "Pathway" %in% names(out)) out$pathway <- out$Pathway
    if (!"padj" %in% names(out) && "pval" %in% names(out)) out$padj <- out$pval
    if (!"size" %in% names(out) && "nGenes" %in% names(out)) out$size <- out$nGenes
    if (!"qvalue" %in% names(out)) out$qvalue <- suppressWarnings(as.numeric(out$padj))
  } else {
    if (!"pathway" %in% names(out) && "ID" %in% names(out)) out$pathway <- out$ID
    if (!"padj" %in% names(out) && "p.adjust" %in% names(out)) out$padj <- out$p.adjust
    if (!"size" %in% names(out) && "Count" %in% names(out)) out$size <- out$Count
    if (!"NES" %in% names(out)) out$NES <- NA_real_
    if ("qvalue" %in% names(out)) out$qvalue <- suppressWarnings(as.numeric(out$qvalue))
  }
  out$padj <- suppressWarnings(as.numeric(out$padj))
  if ("qvalue" %in% names(out)) {
    out$neg_log10_qvalue <- -log10(pmax(out$qvalue, .Machine$double.xmin))
  }
  out$neg_log10_padj <- -log10(pmax(out$padj, .Machine$double.xmin))
  out
}
