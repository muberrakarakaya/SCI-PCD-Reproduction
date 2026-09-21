# R/01_download_data.R
# 01_download_data.R - GEO data download
library(GEOquery)

dir.create("data/raw/GSE5296",   recursive = TRUE, showWarnings = FALSE)
dir.create("data/raw/GSE47681",  recursive = TRUE, showWarnings = FALSE)
dir.create("data/raw/GSE189070", recursive = TRUE, showWarnings = FALSE)

gse5296  <- getGEO("GSE5296",  destdir = "data/raw/GSE5296",  GSEMatrix = TRUE, getGPL = TRUE)
gse47681 <- getGEO("GSE47681", destdir = "data/raw/GSE47681", GSEMatrix = TRUE, getGPL = TRUE)

saveRDS(gse5296,  "data/raw/GSE5296/gse5296.rds")
saveRDS(gse47681, "data/raw/GSE47681/gse47681.rds")

getGEOSuppFiles("GSE189070", baseDir = "data/raw/GSE189070")

message("Data download completed.")
