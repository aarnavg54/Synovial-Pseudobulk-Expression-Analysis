# Package loading and global options.

# -----------------------------------------------------------------------------
library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(bslib)
library(shinyjs)
library(plotly) 
library(DT)
options(shiny.maxRequestSize = 100*1024^2)

# Declared for deployment bundle detection; loaded lazily at runtime via ensure_pkg().
if (FALSE) {
  library(DESeq2)
  library(GSVA)
  library(fgsea)
  library(clusterProfiler)
  library(pROC)
  library(randomForest)
  library(e1071)
  library(class)
}
