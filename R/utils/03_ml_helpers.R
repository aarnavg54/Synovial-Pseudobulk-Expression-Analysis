# Machine Learning tab helpers: feature scaling and friendly error messages.

ml_scale_data <- function(train_x, test_x) {
  m <- colMeans(train_x)
  s <- apply(train_x, 2, sd)
  s[is.na(s) | s == 0] <- 1
  list(
    train = sweep(sweep(train_x, 2, m, "-"), 2, s, "/"),
    test = sweep(sweep(test_x, 2, m, "-"), 2, s, "/")
  )
}
format_ml_error <- function(msg) {
  if (inherits(msg, "condition")) msg <- conditionMessage(msg)
  msg <- as.character(msg)[1]
  if (grepl("at least 8 complete matched samples", msg, ignore.case = TRUE)) {
    return(paste0(
      "Not enough complete samples. You need at least 8 pseudobulk samples with non-missing values for every selected gene and covariate. ",
      "Try fewer genes/covariates, choose a simpler outcome column, or confirm your metadata matches the expression file in Data Setup."
    ))
  }
  if (grepl("Each class needs at least 3", msg, ignore.case = TRUE)) {
    return(paste0(
      "Uneven or too-small groups. Each class (positive and negative) needs at least 3 samples after matching. ",
      "Pick a different outcome column, switch to two-group mode with clearer groups, or filter to cell types with more replicates."
    ))
  }
  if (grepl("Both the positive class and comparison", msg, ignore.case = TRUE)) {
    return(paste0(
      "Only one class is present. For two-group mode, both classes must appear in your data. ",
      "Check your positive/comparison selections, or use '1 vs. All' if you only want one group versus everything else."
    ))
  }
  if (grepl("comparison class that is different", msg, ignore.case = TRUE)) {
    return("Positive and comparison classes must be different. Choose two distinct group labels in Step 1.")
  }
  if (grepl("Select expression genes or upload", msg, ignore.case = TRUE)) {
    return(paste0(
      "No expression features selected. In Step 2, pick one or more genes—or upload a gene-set CSV whose IDs match your dataset."
    ))
  }
  if (grepl("No metadata rows could be matched", msg, ignore.case = TRUE)) {
    return(paste0(
      "Sample IDs do not align between metadata and expression data. ",
      "Return to Data Setup, verify Sample ID and Cell Type columns, then click Lock & Load Data again."
    ))
  }
  if (grepl("All selected predictors are constant", msg, ignore.case = TRUE)) {
    return(paste0(
      "Every predictor has the same value across samples (zero variance). ",
      "Choose genes with more variation, remove constant covariates, or pick a different feature set."
    ))
  }
  if (grepl("too few test samples", msg, ignore.case = TRUE)) {
    return(paste0(
      "The train/test split left too few test samples or only one class in the test set. ",
      "Lower the training fraction (e.g., 0.6) or add more samples per class."
    ))
  }
  if (grepl("valid outcome column", msg, ignore.case = TRUE)) {
    return("Choose an outcome / group column in Step 1.")
  }
  if (grepl("positive class", msg, ignore.case = TRUE)) {
    return("Choose a positive class in Step 1.")
  }
  msg
}
