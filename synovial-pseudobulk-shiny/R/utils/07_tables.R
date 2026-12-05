# DataTables options and display formatting for DE / enrichment tables.

app_dt_options <- function(pageLength = 15) {
  list(
    pageLength = pageLength,
    scrollX = TRUE,
    ordering = FALSE,
    dom = "lfrtip",
    language = list(
      lengthMenu = "Show _MENU_ entries",
      search = "Search:"
    ),
    initComplete = DT::JS(
      "function(settings, json) {",
      "  var api = this.api();",
      "  var $wrap = $(api.table().container());",
      "  if ($wrap.find('.dt-col-tray').length === 0) {",
      "    var $tray = $('<div class=\"dt-col-tray\">' +",
      "      '<div class=\"dt-col-tray-header\">' +",
      "        '<span class=\"dt-col-tray-title\">Hidden columns</span>' +",
      "        '<button type=\"button\" class=\"dt-col-tray-restore\">Restore all</button>' +",
      "      '</div>' +",
      "      '<div class=\"dt-col-tray-chips\"></div>' +",
      "    '</div>');",
      "    var $anchor = $wrap.find('.dataTables_scroll');",
      "    if ($anchor.length) { $anchor.before($tray); }",
      "    else { $wrap.prepend($tray); }",
      "  }",
      "  function refreshTray() {",
      "    var $tray = $wrap.find('.dt-col-tray');",
      "    var $chips = $tray.find('.dt-col-tray-chips').empty();",
      "    var hidden = 0;",
      "    api.columns().every(function() {",
      "      var col = this;",
      "      if (col.visible()) return;",
      "      hidden += 1;",
      "      var title = $.trim($(col.header()).clone().children().remove().end().text()) || ('Column ' + (col.index() + 1));",
      "      var $chip = $('<button type=\"button\" class=\"dt-col-chip\"></button>').text(title);",
      "      $chip.on('click', function(e) { e.preventDefault(); col.visible(true); refreshTray(); paintHeaders(); });",
      "      $chips.append($chip);",
      "    });",
      "    if (hidden > 0) { $tray.addClass('is-open'); } else { $tray.removeClass('is-open'); }",
      "  }",
      "  function paintHeaders() {",
      "    api.columns().every(function() {",
      "      var col = this;",
      "      if (!col.visible()) return;",
      "      var $th = $(col.header());",
      "      $th.addClass('dt-col-hideable');",
      "      if ($th.find('.dt-hide-col').length) return;",
      "      var $btn = $('<button type=\"button\" class=\"dt-hide-col\" title=\"Hide column\" aria-label=\"Hide column\">×</button>');",
      "      $btn.on('click', function(e) {",
      "        e.preventDefault(); e.stopPropagation();",
      "        if (api.columns(':visible').count() <= 1) return;",
      "        col.visible(false);",
      "        refreshTray();",
      "      });",
      "      $th.append($btn);",
      "    });",
      "  }",
      "  $wrap.find('.dt-col-tray-restore').on('click', function(e) {",
      "    e.preventDefault();",
      "    api.columns().visible(true);",
      "    refreshTray();",
      "    paintHeaders();",
      "  });",
      "  api.on('column-visibility.dt', function() { refreshTray(); paintHeaders(); });",
      "  paintHeaders();",
      "  refreshTray();",
      "}"
    )
  )
}
format_leading_edge_cell <- function(genes, n_show = 6) {
  if (is.null(genes) || length(genes) == 0) return("")
  if (is.list(genes)) genes <- unlist(genes, use.names = FALSE)
  genes <- as.character(genes)
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 1 && grepl("[,/]", genes[[1]])) {
    genes <- trimws(unlist(strsplit(genes[[1]], "[,/]")))
    genes <- genes[nzchar(genes)]
  }
  if (length(genes) == 0) return("")
  if (length(genes) <= n_show) {
    return(htmltools::htmlEscape(paste(genes, collapse = ", ")))
  }
  shown <- htmltools::htmlEscape(paste(genes[seq_len(n_show)], collapse = ", "))
  rest <- htmltools::htmlEscape(paste(genes[(n_show + 1):length(genes)], collapse = ", "))
  paste0(
    "<span class=\"le-cell\">", shown,
    " <a href=\"#\" class=\"le-toggle\" onclick=\"var m=this.nextElementSibling; if(!m) return false; ",
    "if(m.style.display==='none'||m.style.display===''){m.style.display='inline'; this.textContent='Show less';} ",
    "else {m.style.display='none'; this.textContent='Show more';} return false;\">Show more</a>",
    "<span class=\"le-more\" style=\"display:none;\">, ", rest, "</span></span>"
  )
}
prepare_de_display_df <- function(df, fdr_thresh, lfc_thresh, padj_method) {
  out <- df
  valid_p <- !is.na(out$pvalue)
  out$padj <- NA_real_
  if (any(valid_p)) {
    out$padj[valid_p] <- p.adjust(out$pvalue[valid_p], method = padj_method)
  }
  out$neg_log10_padj <- -log10(pmax(out$padj, .Machine$double.xmin))
  out$Significant <- !is.na(out$padj) & out$padj <= fdr_thresh &
    !is.na(out$log2FoldChange) & abs(out$log2FoldChange) >= lfc_thresh
  out$Direction <- ifelse(out$Significant & out$log2FoldChange > 0, "Upregulated",
    ifelse(out$Significant & out$log2FoldChange < 0, "Downregulated", "Not significant"))
  out
}
