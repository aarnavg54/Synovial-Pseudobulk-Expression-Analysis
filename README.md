# Synovial Pseudobulk Expression Analysis (R Shiny)

An interactive R Shiny web app for exploring and analyzing **synovial biopsy pseudobulk RNA-seq data**, built during summer research in Dr. Winter's Macrophage Genomics Lab at Northwestern University.

Upload a pseudobulk expression matrix plus sample metadata, then move through seven analysis tabs — from gene-level plots and statistics to differential expression, pathway enrichment, GSVA, and machine-learning classifiers — without writing any code.

## Features

| Tab | What it does | Key methods |
|---|---|---|
| **1. Data Setup** | Upload expression + metadata CSVs, choose the Sample ID and Cell Type columns, lock the dataset, optionally assign group colors | CPM normalization, automatic sample/cell-type matching |
| **2. Visualization** | Box/jitter plots of up to 15 genes, split and colored by up to 3 metadata variables | ggplot2 |
| **3. Stats** | Feature-wise tests for up to 100 genes within a chosen cell type | t-test, Mann-Whitney, ANOVA, Kruskal-Wallis, post-hoc tests, multiple-testing correction |
| **4. Differential Expression** | Transcriptome-wide DE between two groups, optional paired design, interactive volcano plot | DESeq2 |
| **5. Pathways Enrichment** | Enrichment on DE results with bubble / bar / heatmap plots | fgsea, clusterProfiler, MSigDB (Hallmark, GO BP/MF/CC) or custom gene sets |
| **6. GSVA** | Per-sample pathway activity scores and plots | GSVA, ssGSEA, Z-score |
| **7. Machine Learning** | Train/test binary classifiers on selected genes (+ covariates), confusion matrix, variable information | Logistic regression, random forest, SVM, k-NN, naive Bayes |

App-wide: **Download All Progress** (zip of all results and plots), per-tab **Reset**, **Universal Reset**, and a memory-usage warning. See [`docs/TAB_GUIDE.md`](docs/TAB_GUIDE.md) for a walkthrough of each tab.

## Screenshots

All screenshots use the synthetic example data in `example_data/`.

**Differential Expression: interactive volcano plot**

![Volcano plot](docs/images/volcano_plot.png)

**GSVA: pathway activity visualization**

![Pathway activity visualization](docs/images/pathway_activity.png)

## Tech stack

<p>
<img src="https://img.shields.io/badge/R-276DC3?style=for-the-badge&logo=r&logoColor=white" height="22">
<img src="https://img.shields.io/badge/R%20Shiny-276DC3?style=for-the-badge&logo=r&logoColor=white" height="22">
<img src="https://img.shields.io/badge/Plotly-3F4F75?style=for-the-badge&logo=plotly&logoColor=white" height="22">
<img src="https://img.shields.io/badge/Bioconductor-1A81C2?style=for-the-badge" height="22">
<img src="https://img.shields.io/badge/Bootstrap-7952B3?style=for-the-badge&logo=bootstrap&logoColor=white" height="22">
<img src="https://img.shields.io/badge/JavaScript-F7DF1E?style=for-the-badge&logo=javascript&logoColor=black" height="22">
<img src="https://img.shields.io/badge/HTML5-E34F26?style=for-the-badge&logo=html5&logoColor=white" height="22">
<img src="https://img.shields.io/badge/CSS3-1572B6?style=for-the-badge&logo=css3&logoColor=white" height="22">
</p>

Core analysis packages: DESeq2, fgsea, clusterProfiler, GSVA, ggplot2, dplyr, DT, randomForest, e1071.

## Quick start

**Requirements:** R ≥ 4.2 (Bioconductor-compatible).

```bash
git clone https://github.com/aarnavg54/synovial-pseudobulk-shiny.git
cd synovial-pseudobulk-shiny

# 1. Install CRAN + Bioconductor dependencies
Rscript install_dependencies.R

# 2. Build the bundled MSigDB gene-set catalogs (needed for Pathways Enrichment and GSVA database sets)
Rscript scripts/build_msigdb_catalogs.R

# 3. (Optional) generate synthetic example data
Rscript scripts/generate_example_data.R

# 4. Launch
Rscript -e 'shiny::runApp()'
```

To try the app immediately, upload `example_data/example_expression.csv` and `example_data/example_metadata.csv` on the **Data Setup** tab, keep the auto-detected `sample_id` / `cell_type` columns, and click **Lock & Load Data**. The example data is **synthetic** — it contains no patient data.

## Input data format

**Expression CSV** — one row per gene, a `Gene` column, and one column per pseudobulk sample (raw counts):

| Gene | Patient01_Macrophage | Patient01_Fibroblast | … |
|---|---|---|---|
| TNF | 214 | 37 | … |

**Metadata CSV** — one row per pseudobulk, with a sample-ID column, a cell-type column, and any grouping variables you want to analyze (e.g. treatment response, sex):

| sample_id | cell_type | treatment_response |
|---|---|---|
| Patient01 | Macrophage | Responder |

Metadata rows are matched to expression columns by concatenating the sample ID and cell type (in either order) after lower-casing and stripping non-alphanumeric characters, so `Patient01` + `T cell` matches a column named `Patient01_Tcell`. Uploads are limited to 100 MB.

## Repository structure

```
.
├── app.R                          # Entry point: sources everything, calls shinyApp()
├── R/
│   ├── utils/                     # Shared helper functions
│   │   ├── 00_packages.R          #   library() calls + options
│   │   ├── 01_core.R              #   lazy package check, memory diagnostics
│   │   ├── 02_data_prep.R         #   cleaning, CPM normalization, gene-list upload
│   │   ├── 03_ml_helpers.R        #   scaling + friendly ML error messages
│   │   ├── 04_gene_sets.R         #   MSigDB catalogs, custom gene sets
│   │   ├── 05_differential_expression.R
│   │   ├── 06_plotting_and_colors.R
│   │   ├── 07_tables.R            #   DataTables options + display formatting
│   │   └── 08_export.R            #   "Download All Progress" zip builder
│   ├── ui/                        # One file per tab + theme/header
│   │   ├── theme_and_head.R, app_header.R, app_ui.R
│   │   └── tab_01_data_setup.R … tab_07_machine_learning.R
│   └── server/                    # Shared state + one file per tab
│       ├── 00_shared_utilities.R … 04_tab_gating.R
│       ├── 05_data_setup.R … 12_pathway_enrichment.R
│       └── app_server.R
├── www/                           # styles.css, native-color-input.js
├── scripts/                       # build_msigdb_catalogs.R, generate_example_data.R
├── example_data/                  # synthetic demo dataset
├── deploy/deploy_shinyapps.R      # shinyapps.io deployment (credentials via env vars)
├── tests/test_app_loads.R         # smoke test
├── docs/TAB_GUIDE.md
└── install_dependencies.R
```

### How the server is organized

The tabs share state (locked data, DE results, color maps, …), so the server is kept as a single `server()` function — but each module lives in its own file and is pulled in with `source(..., local = TRUE)` (see `R/server/app_server.R`). Files run in the same order as the original single-file app, so behavior is unchanged. To add a feature, create a new file in `R/server/` and add a `source()` line.

## Testing

```bash
Rscript tests/test_app_loads.R
```

Checks that every file parses, the app builds, the full server function runs, and the example data uploads and locks.

## Deployment (shinyapps.io)

Set `SHINYAPPS_NAME`, `SHINYAPPS_TOKEN`, and `SHINYAPPS_SECRET` as environment variables (never commit them), make sure `data/msigdb_catalogs.rds` exists, then run `Rscript deploy/deploy_shinyapps.R`. The app warns when memory usage approaches 1 GB, the free-tier limit.

## Notes

- DESeq2, GSVA, fgsea, clusterProfiler, and the ML packages are loaded lazily; if one is missing the app reports the install command.
- `data/msigdb_catalogs.rds` is generated, not committed (see `.gitignore`).

## Acknowledgments

Developed in the Winter Lab (Macrophage Genomics), Northwestern University.
