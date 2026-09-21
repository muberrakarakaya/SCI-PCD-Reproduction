# ============================================================
# 02_process_bulk.R
# Bulk RNA-seq filtreleme (GSE5296 + GSE47681)
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

# --- 1. Ham veriyi yükle ---
cat("Ham bulk verisi yukleniyor...\n")
gse5296  <- readRDS("data/raw/GSE5296/gse5296_full.rds")
gse47681 <- readRDS("data/raw/GSE47681/gse47681_full.rds")

# --- 2. GSE5296 filtresi ---
cat("GSE5296 filtreleniyor (SCIM-A, 0h sham haric)...\n")
eset <- gse5296[[1]]

keep <- grepl("^SCIM-A_", pData(eset)$title) &
        !grepl("_S_0h-", pData(eset)$title)

eset5296_filt <- eset[, keep]
pData(eset5296_filt)$group <- ifelse(
  grepl("_I_", pData(eset5296_filt)$title), "SCI", "Control"
)

# Log2 donusumu (KRITIK)
exprs(eset5296_filt) <- log2(exprs(eset5296_filt) + 1)

cat("   ->", ncol(eset5296_filt), "ornek |",
    sum(pData(eset5296_filt)$group == "Control"), "kontrol,",
    sum(pData(eset5296_filt)$group == "SCI"), "SCI\n")

# --- 3. GSE47681 filtresi ---
cat("GSE47681 filtreleniyor (sadece WT, Day1 haric)...\n")
eset2 <- gse47681[[1]]

keep2 <- grepl("WT", pData(eset2)$title) &
         !grepl("DAY1", pData(eset2)$title)

eset47681_filt <- eset2[, keep2]
pData(eset47681_filt)$group <- ifelse(
  grepl("SHAM", pData(eset47681_filt)$title), "Control", "SCI"
)

cat("   ->", ncol(eset47681_filt), "ornek |",
    sum(pData(eset47681_filt)$group == "Control"), "kontrol,",
    sum(pData(eset47681_filt)$group == "SCI"), "SCI\n")

# --- 4. Kaydet ---
dir.create("data/processed", showWarnings = FALSE)
saveRDS(eset5296_filt,  "data/processed/eset5296_filt.rds")
saveRDS(eset47681_filt, "data/processed/eset47681_filt.rds")

cat("Bulk isleme tamamlandi.\n")
