# ============================================================
# 04_deg_analysis.R
# Bulk RNA-seq DEG analizi: ComBat + limma
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(sva)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Filtrelenmis verileri yukle ---
cat("Filtrelenmis bulk verileri yukleniyor...\n")
eset5296  <- readRDS("data/processed/eset5296_filt.rds")
eset47681 <- readRDS("data/processed/eset47681_filt.rds")

# --- 2. Gen sembollerini hizala ---
common_genes <- intersect(rownames(eset5296), rownames(eset47681))
cat("Ortak prob sayisi:", length(common_genes), "\n")

expr_5296  <- exprs(eset5296)[common_genes, ]
expr_47681 <- exprs(eset47681)[common_genes, ]

# --- 3. Ornek metadata hazirla ---
meta_5296 <- data.frame(
  sample  = colnames(expr_5296),
  group   = pData(eset5296)$group,
  dataset = "GSE5296",
  stringsAsFactors = FALSE
)
meta_47681 <- data.frame(
  sample  = colnames(expr_47681),
  group   = pData(eset47681)$group,
  dataset = "GSE47681",
  stringsAsFactors = FALSE
)
meta <- rbind(meta_5296, meta_47681)

# --- 4. Ekspresyon matrislerini birlestir ---
expr_all <- cbind(expr_5296, expr_47681)
cat("Birlesmis matris:", nrow(expr_all), "gen x", ncol(expr_all), "ornek\n")

# --- 5. ComBat batch duzeltme ---
cat("ComBat batch duzeltmesi yapiliyor...\n")
batch <- factor(meta$dataset)
mod   <- model.matrix(~ group, data = meta)

expr_combat <- ComBat(
  dat        = expr_all,
  batch      = batch,
  mod        = mod,
  par.prior  = TRUE,
  prior.plots = FALSE
)
cat("ComBat tamamlandi.\n")

# --- 6. limma DEG analizi ---
cat("limma DEG analizi...\n")
group  <- factor(meta$group, levels = c("Control", "SCI"))
design <- model.matrix(~ group)
colnames(design) <- c("Intercept", "SCI_vs_Control")

fit <- lmFit(expr_combat, design)
fit <- eBayes(fit)

deg_table <- topTable(
  fit, coef = "SCI_vs_Control",
  number = Inf, sort.by = "P"
)

# --- 7. DEG filtreleme (p < 0.05, |log2FC| > 1) ---
deg_sig <- deg_table[
  deg_table$adj.P.Val < 0.05 &
  abs(deg_table$logFC) > 1,
]

deg_up   <- deg_sig[deg_sig$logFC >  1, ]
deg_down <- deg_sig[deg_sig$logFC < -1, ]

cat("\n=== DEG Sonuclari ===\n")
cat("Toplam DEG   :", nrow(deg_sig),  "\n")
cat("Yukari (up)  :", nrow(deg_up),   "\n")
cat("Asagi (down) :", nrow(deg_down), "\n")
cat("Makale hedefi: 474 up, 11 down\n")

# --- 8. Kaydet ---
write.csv(deg_table, "results/tables/deg_all.csv")
write.csv(deg_up,    "results/tables/deg_up.csv")
write.csv(deg_down,  "results/tables/deg_down.csv")
saveRDS(expr_combat, "data/processed/expr_combat.rds")
saveRDS(meta,        "data/processed/meta_bulk.rds")

# --- 9. Volcano plot ---
png("results/figures/volcano_bulk.png", width = 800, height = 600, res = 100)
plot(deg_table$logFC, -log10(deg_table$adj.P.Val),
     pch = 20, cex = 0.5,
     col = ifelse(deg_table$adj.P.Val < 0.05 & abs(deg_table$logFC) > 1,
                  ifelse(deg_table$logFC > 0, "red", "blue"), "grey"),
     xlab = "log2 Fold Change", ylab = "-log10(adj.P.Val)",
     main = "Volcano Plot - Bulk SCI vs Control")
abline(v = c(-1, 1), lty = 2, col = "black")
abline(h = -log10(0.05), lty = 2, col = "black")
legend("topright", legend = c("Up", "Down", "NS"),
       col = c("red", "blue", "grey"), pch = 20)
dev.off()

cat("\nKaydedildi:\n")
cat("  -> results/tables/deg_all.csv\n")
cat("  -> results/tables/deg_up.csv\n")
cat("  -> results/tables/deg_down.csv\n")
cat("  -> results/figures/volcano_bulk.png\n")
