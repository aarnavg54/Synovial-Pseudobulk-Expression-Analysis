# Generates a small SYNTHETIC pseudobulk dataset for trying out the app.
# No real patient data is used or included in this repository.
#
# Output (written to example_data/):
#   example_expression.csv  - "Gene" column + one raw-count column per pseudobulk (sample x cell type)
#   example_metadata.csv    - one row per pseudobulk with sample, cell type and group columns
#
# Usage (from the repository root):  Rscript scripts/generate_example_data.R

set.seed(42)

genes <- c(
  "TNF","IL1B","IL6","IL10","IL17A","IFNG","CXCL8","CXCL10","CCL2","CCL3","CCL5","CD14","CD68","CD163","MRC1",
  "MERTK","TREM2","C1QA","C1QB","C1QC","APOE","LYZ","S100A8","S100A9","FCGR3A","HLA-DRA","HLA-DRB1","CD74",
  "CD3D","CD3E","CD4","CD8A","IL7R","CCR7","GZMB","PRF1","NKG7","MS4A1","CD79A","CD19","COL1A1","COL1A2",
  "COL3A1","FAP","THY1","PDPN","CDH11","MMP1","MMP3","MMP13","TIMP1","VCAM1","ICAM1","SPP1","FN1","POSTN",
  "ACTB","GAPDH","B2M","TMSB4X","MALAT1","PTPRC","CD44","STAT1","STAT3","NFKB1","RELA","JUN","FOS","IRF1",
  "IRF7","ISG15","MX1","OAS1","IFIT1","IFIT3","CD86","CD80","CD40","TLR2","TLR4","NLRP3","CASP1","PTGS2",
  "HIF1A","VEGFA","SLC2A1","LDHA","PKM","HK2","MYC","CCND1","BCL2","MCL1","TGFB1","SMAD3","CTGF","ACTA2",
  "ITGAM","ITGAX","CSF1R","CSF1","IL34","MAFB","SPI1","CEBPB","PPARG","LPL","FABP4","CD36","MARCO","SIGLEC1"
)
n_genes <- length(genes)

samples    <- sprintf("Patient%02d", 1:12)
cell_types <- c("Macrophage", "Fibroblast", "T cell")
group      <- rep(c("Responder", "NonResponder"), each = 6)
names(group) <- samples

meta <- expand.grid(sample_id = samples, cell_type = cell_types, stringsAsFactors = FALSE)
meta$treatment_response <- group[meta$sample_id]
meta$sex <- rep(c("F", "M"), length.out = nrow(meta))
meta <- meta[order(meta$sample_id, meta$cell_type), ]
rownames(meta) <- NULL

base_mean <- rexp(n_genes, rate = 1 / 200) + 5
counts <- sapply(seq_len(nrow(meta)), function(i) {
  mu <- base_mean
  # cell-type-specific signal
  if (meta$cell_type[i] == "Macrophage") mu[genes %in% c("CD68","CD163","C1QA","C1QB","C1QC","MRC1","MERTK")] <- mu[genes %in% c("CD68","CD163","C1QA","C1QB","C1QC","MRC1","MERTK")] * 8
  if (meta$cell_type[i] == "Fibroblast") mu[genes %in% c("COL1A1","COL1A2","COL3A1","FAP","THY1","PDPN","POSTN")] <- mu[genes %in% c("COL1A1","COL1A2","COL3A1","FAP","THY1","PDPN","POSTN")] * 8
  if (meta$cell_type[i] == "T cell") mu[genes %in% c("CD3D","CD3E","CD4","CD8A","IL7R")] <- mu[genes %in% c("CD3D","CD3E","CD4","CD8A","IL7R")] * 8
  # group-level signal (inflammatory genes higher in NonResponder)
  if (meta$treatment_response[i] == "NonResponder") mu[genes %in% c("TNF","IL1B","IL6","CXCL8","STAT1","IRF1","ISG15","MX1")] <- mu[genes %in% c("TNF","IL1B","IL6","CXCL8","STAT1","IRF1","ISG15","MX1")] * 3
  rnbinom(n_genes, mu = mu, size = 10)
})
colnames(counts) <- paste0(meta$sample_id, "_", gsub(" ", "", meta$cell_type))

expr <- data.frame(Gene = genes, counts, check.names = FALSE)

dir.create("example_data", showWarnings = FALSE)
write.csv(expr, "example_data/example_expression.csv", row.names = FALSE)
write.csv(meta, "example_data/example_metadata.csv", row.names = FALSE)
cat("Wrote example_data/example_expression.csv (", n_genes, "genes x", nrow(meta), "pseudobulks )\n")
cat("Wrote example_data/example_metadata.csv\n")
