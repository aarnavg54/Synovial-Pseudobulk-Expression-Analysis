# SERVER module — Tab: Machine Learning
# Sourced with local = TRUE from app_server.R, so it shares the server() environment
# (input, output, session and every reactive defined in earlier modules).

#############################################################################
# TAB: Machine Learning  (SERVER)
# Train/test binary classifiers; metrics, Plotly confusion matrix, variables
#############################################################################

ml_analysis <- eventReactive(input$run_ml, {
  req(is_locked())
  on.exit(free_memory(), add = TRUE)
  
  meta <- get_analysis_metadata()
  expr <- build_expression_matrix(dataset_data())
  
  group_col <- input$ml_group_col
  pos <- input$ml_positive_class
  neg <- input$ml_negative_class
  
  validate(
    need(!is.null(group_col) && group_col %in% colnames(meta), "Choose a valid outcome column."),
    need(!is.null(pos) && nzchar(pos), "Choose a positive class.")
  )
  
  meta <- meta[!is.na(meta$regex_id) & meta$regex_id %in% colnames(expr), , drop = FALSE]
  meta <- meta[!duplicated(meta$regex_id), , drop = FALSE]
  validate(need(nrow(meta) > 0, "No metadata rows could be matched to expression columns."))
  
  labels <- trimws(as.character(meta[[group_col]]))
  keep <- !is.na(labels) & nzchar(labels)
  
  if (identical(input$ml_comparison, "two_group")) {
    validate(need(!is.null(neg) && nzchar(neg) && neg != pos, "Choose a comparison class that is different from the positive class."))
    keep <- keep & labels %in% c(pos, neg)
    target <- ifelse(labels[keep] == pos, "Positive", "Negative")
  } else {
    target <- ifelse(labels[keep] == pos, "Positive", "Negative")
  }
  
  meta <- meta[keep, , drop = FALSE]
  validate(need(length(unique(target)) == 2, "Both the positive class and comparison samples are required."))
  
  feature_genes <- input$ml_genes
  validate(need(length(feature_genes) > 0, "Select expression genes or upload a gene list with matched gene IDs."))
  
  feature_genes <- unique(feature_genes)
  if (length(feature_genes) > 50) {
    gene_variance <- apply(log1p(expr[feature_genes, meta$regex_id, drop = FALSE]), 1, var, na.rm = TRUE)
    feature_genes <- names(sort(gene_variance, decreasing = TRUE))[seq_len(50)]
    showNotification(
      "More than 50 expression features were selected. The 50 most variable genes were used to keep the model responsive.",
      type = "warning", duration = 8
    )
  }
  
  x_expr <- t(log1p(expr[feature_genes, meta$regex_id, drop = FALSE]))
  colnames(x_expr) <- paste0("Gene_", make.names(feature_genes, unique = TRUE))
  dat <- as.data.frame(x_expr, check.names = FALSE)
  
  covars <- input$ml_covariates
  covars <- covars[covars %in% colnames(meta) & covars != group_col &
                     covars != input$user_bio_sample_col & covars != input$user_cell_col]
  if (length(covars) > 0) {
    cov_df <- meta[, covars, drop = FALSE]
    colnames(cov_df) <- paste0("Covariate_", make.names(colnames(cov_df), unique = TRUE))
    dat <- cbind(dat, cov_df)
  }
  
  dat$Target <- factor(target, levels = c("Negative", "Positive"))
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  validate(
    need(nrow(dat) >= 8, "At least 8 complete matched samples are required for machine learning analysis."),
    need(all(table(dat$Target) >= 3), "Each class needs at least 3 complete matched samples.")
  )
  
  x <- model.matrix(Target ~ . - 1, data = dat)[, , drop = FALSE]
  non_constant <- apply(x, 2, function(z) length(unique(z)) > 1)
  x <- x[, non_constant, drop = FALSE]
  y <- dat$Target
  
  validate(need(ncol(x) > 0, "All selected predictors are constant after matching samples. Choose different genes or covariates."))
  
  set.seed(20260729)
  train_idx <- unlist(lapply(split(seq_along(y), y), function(i) {
    sample(i, max(2, min(length(i) - 1, floor(length(i) * input$ml_train_fraction))))
  }))
  train_idx <- sort(unique(train_idx))
  test_idx <- setdiff(seq_along(y), train_idx)
  
  validate(need(
    length(test_idx) >= 2 && length(unique(y[test_idx])) == 2,
    "The selected split leaves too few test samples. Add samples or lower the training fraction so both classes remain in the test set."
  ))
  
  train_x <- x[train_idx, , drop = FALSE]
  test_x <- x[test_idx, , drop = FALSE]
  train_y <- y[train_idx]
  test_y <- y[test_idx]
  
  model_name <- input$ml_model
  fit <- NULL
  prob <- NULL
  p_values <- NULL
  pseudo_r2 <- NA_real_
  model_pvalue <- NA_real_
  
  if (model_name == "logistic") {
    ensure_pkg("stats")
    fit <- stats::glm(
      train_y ~ .,
      data = data.frame(train_y = train_y, train_x, check.names = FALSE),
      family = binomial()
    )
    prob <- as.numeric(stats::predict(fit, newdata = data.frame(test_x, check.names = FALSE), type = "response"))
    sm <- summary(fit)$coefficients
    p_values <- sm[-1, 4]
    pseudo_r2 <- 1 - fit$deviance / fit$null.deviance
    model_pvalue <- stats::pchisq(
      fit$null.deviance - fit$deviance,
      df = fit$df.null - fit$df.residual,
      lower.tail = FALSE
    )
  } else if (model_name == "rf") {
    ensure_pkg("randomForest")
    fit <- randomForest::randomForest(x = train_x, y = train_y, ntree = 500, importance = TRUE)
    prob <- stats::predict(fit, test_x, type = "prob")[, "Positive"]
  } else if (model_name == "svm") {
    ensure_pkg("e1071")
    sc <- ml_scale_data(train_x, test_x)
    fit <- e1071::svm(x = sc$train, y = train_y, probability = TRUE)
    pred <- predict(fit, sc$test, probability = TRUE)
    prob <- attr(pred, "probabilities")[, "Positive"]
  } else if (model_name == "knn") {
    ensure_pkg("class")
    sc <- ml_scale_data(train_x, test_x)
    k <- min(5, max(1, floor(sqrt(nrow(sc$train)))))
    pred <- class::knn(sc$train, sc$test, cl = train_y, k = k, prob = TRUE)
    pr <- attr(pred, "prob")
    prob <- ifelse(pred == "Positive", pr, 1 - pr)
    fit <- list(k = k)
  } else {
    ensure_pkg("e1071")
    fit <- e1071::naiveBayes(x = train_x, y = train_y)
    prob <- predict(fit, test_x, type = "raw")[, "Positive"]
  }
  
  prob <- pmin(pmax(as.numeric(prob), 0), 1)
  
  auc <- tryCatch({
    ensure_pkg("pROC")
    as.numeric(pROC::auc(pROC::roc(test_y, prob, levels = c("Negative", "Positive"), direction = "<", quiet = TRUE)))
  }, error = function(e) NA_real_)
  
  variable_info <- data.frame(
    Variable = colnames(x),
    Type = ifelse(grepl("^Gene_", colnames(x)), "Gene expression", "Covariate"),
    stringsAsFactors = FALSE
  )
  
  if (model_name == "logistic") {
    coef_vals <- unname(stats::coef(fit)[-1])
    names(coef_vals) <- names(stats::coef(fit))[-1]
    variable_info$Coefficient <- unname(coef_vals[match(variable_info$Variable, names(coef_vals))])
    variable_info$P_Value <- unname(p_values[match(variable_info$Variable, names(p_values))])
  } else if (model_name == "rf") {
    im <- randomForest::importance(fit)
    variable_info$Importance <- unname(im[match(variable_info$Variable, rownames(im)), 1])
  }
  
  list(
    probability = prob,
    truth = test_y,
    auc = auc,
    pseudo_r2 = pseudo_r2,
    model_pvalue = model_pvalue,
    variables = variable_info,
    model = model_name,
    n_train = length(train_idx),
    n_test = length(test_idx),
    positive = pos,
    feature_count = length(feature_genes),
    covariates = covars
  )
}, ignoreInit = TRUE)

ml_safe_result <- reactive({
  tryCatch(
    list(result = ml_analysis(), error = NULL),
    error = function(e) list(result = NULL, error = format_ml_error(e))
  )
})

ml_confusion <- reactive({
  res <- ml_analysis()
  predicted <- factor(
    ifelse(res$probability >= input$ml_threshold, "Positive", "Negative"),
    levels = c("Negative", "Positive")
  )
  tab <- table(Observed = res$truth, Predicted = predicted)
  list(
    table = tab,
    accuracy = sum(diag(tab)) / sum(tab),
    sensitivity = if (sum(tab["Positive", ]) > 0) tab["Positive", "Positive"] / sum(tab["Positive", ]) else NA_real_,
    specificity = if (sum(tab["Negative", ]) > 0) tab["Negative", "Negative"] / sum(tab["Negative", ]) else NA_real_
  )
})

output$ml_metrics_ui <- renderUI({
  if (!is_locked()) {
    return(div("Lock your data in Data Setup to enable machine learning analysis.",
               style = "color: #94a3b8; font-style: italic;"))
  }
  if (is.null(input$run_ml) || input$run_ml == 0) {
    return(div("Choose a grouping column, genes, and model, then click Run Machine Learning Analysis.",
               style = "color: #94a3b8; font-style: italic;"))
  }
  
  safe <- ml_safe_result()
  if (!is.null(safe$error)) return(ml_error_box(safe$error))
  
  res <- safe$result
  cm <- ml_confusion()
  r2 <- if (is.na(res$pseudo_r2)) "Not available" else formatC(res$pseudo_r2, format = "f", digits = 3)
  p_text <- if (is.na(res$model_pvalue)) "Not available" else formatC(res$model_pvalue, format = "e", digits = 2)
  
  metric_row <- fluidRow(
    column(3, div(class = "ml-metric", div(class = "ml-metric-label", "Accuracy"), div(class = "ml-metric-value", formatC(cm$accuracy, format = "f", digits = 3)))),
    column(3, div(class = "ml-metric", div(class = "ml-metric-label", "AUC"), div(class = "ml-metric-value", formatC(res$auc, format = "f", digits = 3)))),
    column(3, div(class = "ml-metric", div(class = "ml-metric-label", "McFadden R-squared"), div(class = "ml-metric-value", r2))),
    column(3, div(class = "ml-metric", div(class = "ml-metric-label", "Model p-value"), div(class = "ml-metric-value", p_text)))
  )
  
  tagList(
    metric_row,
    div(
      class = "instruction-box", style = "margin-top: 8px;",
      paste0(
        "Model: ", res$model,
        " | Training samples: ", res$n_train,
        " | Test samples: ", res$n_test,
        " | Expression features: ", res$feature_count,
        if (length(res$covariates) > 0) paste0(" | Covariates: ", paste(res$covariates, collapse = ", ")) else ""
      )
    )
  )
})

output$ml_confusion_ui <- renderUI({
  if (!is_locked() || is.null(input$run_ml) || input$run_ml == 0) return(NULL)
  safe <- ml_safe_result()
  if (!is.null(safe$error)) return(ml_error_box(safe$error))
  plotlyOutput("ml_confusion_plot", height = "380px")
})

output$ml_confusion_plot <- renderPlotly({
  cm <- ml_confusion()
  d <- as.data.frame(cm$table)
  names(d) <- c("Observed", "Predicted", "Count")
  
  p <- ggplot(d, aes(Predicted, Observed, fill = Count, text = paste0("Count: ", Count))) +
    geom_tile(color = "white") +
    geom_text(aes(label = Count), size = 7, fontface = "bold") +
    scale_fill_gradient(low = "#ecfdf5", high = "#4a8c82") +
    labs(
      title = paste0("Confusion Matrix at Threshold ", input$ml_threshold),
      subtitle = paste0(
        "Accuracy: ", formatC(cm$accuracy, format = "f", digits = 3),
        " | Sensitivity: ", formatC(cm$sensitivity, format = "f", digits = 3),
        " | Specificity: ", formatC(cm$specificity, format = "f", digits = 3)
      ),
      x = "Predicted Class",
      y = "Observed Class"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", color = "#4a8c82"),
      panel.grid = element_blank()
    )
  
  store_export_plot("machine_learning_confusion", p)
  
  ggplotly(p, tooltip = "text") %>%
    layout(margin = list(t = 80, r = 40, b = 60, l = 60), autosize = TRUE) %>%
    config(displaylogo = FALSE, modeBarButtonsToAdd = list("toImage"))
})

output$ml_variables_ui <- renderUI({
  if (!is_locked() || is.null(input$run_ml) || input$run_ml == 0) return(NULL)
  safe <- ml_safe_result()
  if (!is.null(safe$error)) return(ml_error_box(safe$error))
  div(class = "plot-box", DTOutput("ml_variables_table"))
})

output$ml_variables_table <- renderDT({
  safe <- ml_safe_result()
  req(is.null(safe$error))
  datatable(
    safe$result$variables,
    rownames = FALSE,
    options = app_dt_options(pageLength = 15),
    class = "display stripe hover compact nowrap"
  )
})
