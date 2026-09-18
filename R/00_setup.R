# 00_setup.R — Paket kurulumu
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
if (!file.exists("renv.lock")) renv::init()

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

bioc_pkgs <- c("GEOquery", "limma", "Seurat", "GSVA", "sva",
               "preprocessCore", "clusterProfiler", "org.Mm.eg.db")
cran_pkgs <- c("glmnet", "randomForest", "pROC", "pheatmap",
               "ggplot2", "dplyr", "tidyr", "cowplot")

for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE)
}
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

message("Setup tamamlandi.")# R/00_setup.R
