# Tab Guide

Tabs 2–7 stay locked until you lock your data on **Data Setup**. Each tab has a **Reset Tab** button; the header has **Universal Reset** and **Download All Progress**.

Each tab corresponds to one UI file in `R/ui/` and one server file in `R/server/`:

| Tab | UI file | Server file |
|---|---|---|
| Data Setup | `tab_01_data_setup.R` | `05_data_setup.R` |
| Visualization | `tab_02_visualization.R` | `07_visualization.R` |
| Stats | `tab_03_stats.R` | `08_stats.R` |
| Differential Expression | `tab_04_differential_expression.R` | `10_differential_expression.R` |
| Pathways Enrichment | `tab_05_pathway_enrichment.R` | `12_pathway_enrichment.R` |
| GSVA | `tab_06_gsva.R` | `11_gsva.R` |
| Machine Learning | `tab_07_machine_learning.R` | `09_machine_learning.R` |

Cross-tab logic (gene syncing, locking, tab gating, resets) is in `R/server/00`–`04` and `06_gene_sync.R`.

## 1. Data Setup
Upload the expression and metadata CSVs, confirm the **Sample ID** and **Cell Type** columns (auto-detected from column names), and click **Lock & Load Data**. After locking, the **Optional Group Colors** panel lets you set colors per metadata column (up to 20 groups per column); colors are reused in every plot.

## 2. Visualization
Pick up to 15 genes and up to 3 metadata variables to color and split by, then **Generate Plot** for faceted box/jitter plots. **Sync Genes** copies the gene selection from other tabs.

## 3. Stats
Choose a target cell type, a grouping variable, and a test — t-test (equal or Welch variance), Mann-Whitney, ANOVA, or Kruskal-Wallis — plus optional post-hoc tests, a multiple-testing correction, and an adjusted p-value threshold. Run on up to 100 genes, download the table, and visualize significant results.

## 4. Differential Expression
Select a cell type, design factor, and reference/target groups. Optionally enable a **paired analysis** by a second factor (e.g., patient). Runs DESeq2 and produces an interactive volcano plot (adjustable FDR/log2FC thresholds, manual or top-X gene highlighting) and a downloadable results table.

## 5. Pathways Enrichment
Requires DE results. Choose MSigDB collections (Hallmark, GO BP/MF/CC), custom gene sets, or both. Run **fgsea** (ranked by a chosen statistic) and/or **clusterProfiler** (over-representation on a gene list built from FDR / log2FC / top-N filters). Plot as bubble, bar, or heatmap, and download both result tables.

## 6. GSVA
Score gene sets per sample with GSVA, ssGSEA, or Z-score, with count transformation and algorithm-specific options. Gene sets can come from MSigDB or your synced genes (exportable as a custom pathway CSV). Plot pathway activity split by metadata, and download scores.

## 7. Machine Learning
Choose an outcome column, a two-group or one-vs-all setup, genes (max 50) and optional covariates, a model (logistic regression, random forest, SVM, k-NN, naive Bayes) and a training fraction. Review performance metrics, an interactive confusion matrix with an adjustable classification threshold, and variable information.
