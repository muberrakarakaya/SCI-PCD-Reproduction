# ============================================================
# 03_process_singlecell.R
# GSE189070 single-cell: QC + doublet + normalizasyon
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(scDblFinder)
  library(SingleCellExperiment)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

# --- 1. Load raw data ---
cat("Loading raw single-cell data...\n")
seurat_raw <- readRDS("data/processed/seurat_raw.rds")

# --- 2. QC metrikleri ---
cat("QC metrikleri is being calculated...\n")
seurat_raw[["percent.mt"]]   <- PercentageFeatureSet(seurat_raw, pattern = "^mt-")
seurat_raw[["percent.ribo"]] <- PercentageFeatureSet(seurat_raw, pattern = "^Rp[sl]")
seurat_raw[["percent.hb"]]   <- PercentageFeatureSet(seurat_raw, pattern = "^Hb[ab]")

# --- 3. Siki QC filtresi ---
cat("Siki QC filtresi uygulaniyor...\n")
seurat_strict <- subset(
  seurat_raw,
  subset = nFeature_RNA < 4000 &
           nFeature_RNA > 200 &
           percent.mt   < 10 &
           percent.ribo > 3 &
           percent.hb   < 0.1
)
cat("   Siki filtre sonrasi:", ncol(seurat_strict), "cell\n")

# --- 4. Normalize + JoinLayers ---
seurat_strict <- NormalizeData(seurat_strict, verbose = FALSE)
mem.maxVSize(32000)
seurat_strict[["RNA"]] <- JoinLayers(seurat_strict[["RNA"]])

# --- 5. Doublet tespiti ---
cat("Doublet tespiti (10-15 dk)...\n")
sce <- as.SingleCellExperiment(seurat_strict)
sce <- scDblFinder(sce, samples = "sample")

seurat_strict$doublet_class <- sce$scDblFinder.class
cat("   Doublet ratio:",
    round(mean(sce$scDblFinder.class == "doublet") * 100, 1), "%\n")

# --- 6. Singlet'leri tut ---
seurat_clean <- subset(seurat_strict, subset = doublet_class == "singlet")
cat("Clean cell count:", ncol(seurat_clean), "\n")

# --- 7. Kaydet ---
saveRDS(seurat_clean, "data/processed/seurat_clean.rds")

# --- 8. Ozet ---
cat("\nGrup distribution:\n");  print(table(seurat_clean$group))
cat("\nSample distribution:\n"); print(table(seurat_clean$sample))

sink("results/session_info_singlecell.txt")
sessionInfo()
sink()

cat("\nSaved: data/processed/seurat_clean.rds\n")
