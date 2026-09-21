# ============================================================
# 09_immune_infiltration.R
# ssGSEA ile immun hucre infiltrasyonu
# ============================================================

suppressPackageStartupMessages({
  library(GSVA)
  library(ggplot2)
  library(reshape2)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Veri ---
cat("Veri yukleniyor...\n")
expr_sym <- readRDS("data/processed/expr_symbols.rds")
meta     <- readRDS("data/processed/meta_bulk.rds")

# --- 2. Immun marker listesi ---
immune_sets <- list(
  M0_Macrophage   = c("Cd68", "Mrc1", "Csf1r", "Itgam"),
  M1_Macrophage   = c("Nos2", "Il1b", "Tnf", "Cxcl10", "Il6"),
  M2_Macrophage   = c("Arg1", "Mrc1", "Il10", "Tgfb1"),
  Neutrophil      = c("Ly6g", "S100a8", "S100a9", "Elane"),
  Plasma_Cell     = c("Cd19", "Ms4a1", "Cd79a", "Ighm"),
  B_Cell          = c("Cd19", "Ms4a1", "Cd79b"),
  T_Cell          = c("Cd3e", "Cd3d", "Cd3g", "Cd4", "Cd8a"),
  Treg            = c("Foxp3", "Il2ra", "Ctla4"),
  NK_Cell         = c("Nkg7", "Klrb1c", "Gzma", "Prf1"),
  Dendritic_Cell  = c("Itgax", "Cd209a", "H2-Ab1"),
  Microglia       = c("P2ry12", "Tmem119", "Cx3cr1"),
  Astrocyte       = c("Gfap", "Aqp4", "S100b"),
  CD4_Naive       = c("Cd4", "Ccr7", "Sell"),
  CD8_Naive       = c("Cd8a", "Ccr7", "Sell"),
  Gamma_Delta_T   = c("Trdc", "Trgc1", "Trgc2")
)

immune_sets <- lapply(immune_sets, function(x) intersect(x, rownames(expr_sym)))
immune_sets <- immune_sets[sapply(immune_sets, length) >= 2]
cat("Kullanilabilir immun hucre tipi:", length(immune_sets), "\n")

# --- 3. ssGSEA ---
cat("ssGSEA skorlamasi...\n")
ssgsea_scores <- gsva(
  ssgseaParam(expr_sym, immune_sets, normalize = TRUE),
  verbose = FALSE
)
cat("Skor matrisi:", nrow(ssgsea_scores), "x", ncol(ssgsea_scores), "\n")

# --- 4. Data frame hazirla (sample x cell_type) ---
immune_df <- data.frame(
  sample = colnames(ssgsea_scores),
  group  = meta$group,
  stringsAsFactors = FALSE
)

# ssgsea_scores: satir = hucre tipi, sutun = ornek
for (ct in rownames(ssgsea_scores)) {
  immune_df[[ct]] <- as.numeric(ssgsea_scores[ct, ])
}

cat("immune_df boyutu:", nrow(immune_df), "x", ncol(immune_df), "\n")
cat("Sutunlar:", paste(colnames(immune_df), collapse = ", "), "\n")

# --- 5. Wilcoxon testleri (vektor bazli) ---
cat("\n=== Wilcoxon Testleri ===\n")
test_results <- data.frame(
  cell_type = character(),
  p_value   = numeric(),
  control   = numeric(),
  sci       = numeric(),
  stringsAsFactors = FALSE
)

for (ct in rownames(ssgsea_scores)) {
  control_vals <- immune_df[[ct]][immune_df$group == "Control"]
  sci_vals     <- immune_df[[ct]][immune_df$group == "SCI"]
  
  wt <- wilcox.test(control_vals, sci_vals)
  
  test_results <- rbind(test_results, data.frame(
    cell_type = ct,
    p_value   = wt$p.value,
    control   = mean(control_vals),
    sci       = mean(sci_vals),
    stringsAsFactors = FALSE
  ))
}

test_results <- test_results[order(test_results$p_value), ]
print(test_results)

write.csv(test_results, "results/tables/immune_tests.csv", row.names = FALSE)
write.csv(immune_df,     "results/tables/immune_scores.csv", row.names = FALSE)

# --- 6. Boxplot ---
cat("\nGorseller olusturuluyor...\n")
immune_long <- melt(immune_df, id.vars = c("sample", "group"),
                    variable.name = "cell_type", value.name = "score")

p <- ggplot(immune_long, aes(x = cell_type, y = score, fill = group)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9)) +
  labs(title = "Immune Cell Infiltration (ssGSEA)",
       x = "", y = "ssGSEA Score") +
  scale_fill_manual(values = c("Control" = "lightblue", "SCI" = "salmon"))

ggsave("results/figures/immune_boxplot.png", p,
       width = 14, height = 7, dpi = 100)

# --- 7. Korelasyon: karakteristik genler vs immun hucreler ---
cat("\nKorelasyon hesaplaniyor...\n")
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
paper_genes <- intersect(paper_genes, rownames(expr_sym))

cor_matrix <- matrix(NA,
                     nrow = length(paper_genes),
                     ncol = nrow(ssgsea_scores))
rownames(cor_matrix) <- paper_genes
colnames(cor_matrix) <- rownames(ssgsea_scores)

for (g in paper_genes) {
  for (ct in rownames(ssgsea_scores)) {
    cor_matrix[g, ct] <- cor(expr_sym[g, ],
                              as.numeric(ssgsea_scores[ct, ]),
                              method = "spearman")
  }
}

write.csv(cor_matrix, "results/tables/immune_correlation.csv")
cat("\nKorelasyon matrisi kaydedildi.\n")
print(round(cor_matrix, 3))

# --- 8. Heatmap ---
png("results/figures/immune_correlation_heatmap.png",
    width = 1000, height = 500, res = 100)
image(t(cor_matrix[nrow(cor_matrix):1, ]),
      col = colorRampPalette(c("blue", "white", "red"))(50),
      axes = FALSE,
      zlim = c(-1, 1),
      main = "Karakteristik Genler vs Immun Hucreler")
axis(1, at = seq(0, 1, length.out = ncol(cor_matrix)),
     labels = colnames(cor_matrix), las = 2, cex.axis = 0.8)
axis(2, at = seq(0, 1, length.out = nrow(cor_matrix)),
     labels = rev(rownames(cor_matrix)), las = 2, cex.axis = 0.8)
dev.off()

saveRDS(ssgsea_scores, "data/processed/ssgsea_immune.rds")

cat("\nKaydedildi:\n")
cat("  -> results/tables/immune_tests.csv\n")
cat("  -> results/tables/immune_scores.csv\n")
cat("  -> results/tables/immune_correlation.csv\n")
cat("  -> results/figures/immune_boxplot.png\n")
cat("  -> results/figures/immune_correlation_heatmap.png\n")
