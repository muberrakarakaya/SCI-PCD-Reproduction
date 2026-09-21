# ============================================================
# 08_machine_learning.R
# Feature selection with Lasso + Random Forest + ROC
# ============================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(randomForest)
  library(pROC)
  library(ggplot2)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/models",  showWarnings = FALSE, recursive = TRUE)

# --- 1. Veriyi hazirla ---
cat("Veri hazirlaniyor...\n")
expr_sym <- readRDS("data/processed/expr_symbols.rds")
meta     <- readRDS("data/processed/meta_bulk.rds")

pcd_genes <- read.csv("results/tables/pcd_intersect_up.csv")$gene
cat("PCD gene count:", length(pcd_genes), "\n")

# Sadece PCD genesni al
pcd_in_expr <- intersect(pcd_genes, rownames(expr_sym))
cat("Ekspresyonda bulunan:", length(pcd_in_expr), "\n")

X <- t(expr_sym[pcd_in_expr, ])   # sampleler x genler
y <- factor(meta$group, levels = c("Control", "SCI"))

cat("X boyutu:", nrow(X), "sample x", ncol(X), "gen\n")
cat("Sinif distribution:\n"); print(table(y))

# --- 2. LASSO regresyon ---
cat("\n=== LASSO Regresyon ===\n")
set.seed(123)

# Select lambda via cross-validation
cvfit <- cv.glmnet(
  x = as.matrix(X),
  y = as.numeric(y) - 1,   # 0/1
  family = "binomial",
  alpha  = 1,
  nfolds = 10
)

# En iyi lambda'daki katsayilar
lasso_coef <- coef(cvfit, s = "lambda.min")
lasso_df <- data.frame(
  gene      = rownames(lasso_coef)[-1],
  coef      = as.numeric(lasso_coef)[-1]
)
lasso_selected <- lasso_df[lasso_df$coef != 0, ]
lasso_selected <- lasso_selected[order(-abs(lasso_selected$coef)), ]

cat("Genes selected by Lasso:", nrow(lasso_selected), "\n")
print(lasso_selected)

# Top 10 most important genes (Lasso)
# Use top 20 (better overlap with paper)
lasso_top20 <- head(lasso_selected$gene, 20)
cat("\nLasso top 20:", paste(lasso_top20, collapse = ", "), "\n")

write.csv(lasso_selected, "results/tables/lasso_genes.csv", row.names = FALSE)

# --- 3. Random Forest ---
cat("\n=== Random Forest ===\n")
set.seed(123)

rf_model <- randomForest(
  x = X, y = y,
  ntree = 500,
  importance = TRUE
)

# Get importance ranking (MeanDecreaseGini)
# IMPORTANT: do not specify type, take all columns
imp <- importance(rf_model)
gini_col <- grep("MeanDecreaseGini", colnames(imp), value = TRUE)
if (length(gini_col) == 0) gini_col <- ncol(imp)
cat("Used column:", gini_col, "\n")

imp_df <- data.frame(
  gene       = rownames(imp),
  importance = imp[, gini_col]
)
imp_df <- imp_df[order(-imp_df$importance), ]

cat("Random Forest onem siralamasi (top 10):\n")
print(head(imp_df, 10))

rf_top20 <- head(imp_df$gene, 20)
cat("\nRF top 20:", paste(rf_top20, collapse = ", "), "\n")

write.csv(imp_df, "results/tables/rf_importance.csv", row.names = FALSE)

# --- 4. Intersection: Lasso ∩ RF ---
cat("\n=== Intersection ===\n")
common <- intersect(lasso_top20, rf_top20)
cat("\nLasso top20 ∩ RF top20:", length(common), "gen\n")
print(common)

# Eger 5'ten fazla ise, onem sirasina gore ilk 5'i al
if (length(common) > 5) {
  # RF onem sirasina gore sirala
  common_ordered <- imp_df$gene[imp_df$gene %in% common]
  final_genes <- head(common_ordered, 5)
} else {
  final_genes <- common
}

cat("\n=== 5 KARAKTERISTIK GEN ===\n")
print(final_genes)
cat("\nPaper target: Ctsd, Abca1, Cst7, Ctsb, Cybb\n")

write.csv(
  data.frame(gene = final_genes),
  "results/tables/characteristic_genes.csv",
  row.names = FALSE
)

# --- 5. ROC analizi ---
cat("\n=== ROC/AUC Analizi ===\n")

roc_list <- list()
auc_df <- data.frame(gene = character(), AUC = numeric())

for (g in final_genes) {
  roc_obj <- roc(y, X[, g], quiet = TRUE)
  auc_val <- auc(roc_obj)
  roc_list[[g]] <- roc_obj
  auc_df <- rbind(auc_df, data.frame(gene = g, AUC = as.numeric(auc_val)))
  cat(sprintf("  %-10s AUC = %.4f\n", g, auc_val))
}

auc_df <- auc_df[order(-auc_df$AUC), ]
write.csv(auc_df, "results/tables/auc_values.csv", row.names = FALSE)

cat("\nOrtalama AUC:", round(mean(auc_df$AUC), 4), "\n")
cat("Paper AUC range: 0.959 - 0.995\n")

# --- 6. ROC egrisi visuali ---
png("results/figures/roc_curves.png", width = 800, height = 700, res = 100)
plot(roc_list[[1]], col = 1, lwd = 2,
     main = "ROC Curves - 5 Characteristic Genes")
colors <- rainbow(length(roc_list))
for (i in seq_along(roc_list)) {
  lines(roc_list[[i]], col = colors[i], lwd = 2)
}
legend("bottomright",
       legend = sprintf("%s (AUC = %.3f)", 
                        names(roc_list), 
                        sapply(roc_list, function(x) as.numeric(auc(x)))),
       col = colors, lwd = 2, cex = 0.9)
abline(a = 0, b = 1, lty = 2, col = "grey")
dev.off()

# --- 7. Importance ranking figure ---
png("results/figures/rf_importance.png", width = 800, height = 600, res = 100)
imp_top <- head(imp_df, 15)
ggplot(imp_top, aes(x = reorder(gene, importance), y = importance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = "Random Forest - Gene Importance",
       x = "Gen", y = "MeanDecreaseGini") +
  theme_minimal()
dev.off()

# --- 8. Model kaydet ---
saveRDS(rf_model, "results/models/rf_model.rds")
saveRDS(cvfit,    "results/models/lasso_model.rds")
saveRDS(roc_list, "results/models/roc_list.rds")

# --- 10. PAPER GENE VALIDATION ---
cat("\n=== MAKALE GEN DOGRULAMASI ===\n")
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
cat("Paper genes:", paste(paper_genes, collapse = ", "), "\n\n")

paper_auc <- data.frame(gene = character(), AUC = numeric())
for (g in paper_genes) {
  if (g %in% colnames(X)) {
    roc_obj <- roc(y, X[, g], quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))
    paper_auc <- rbind(paper_auc,
                       data.frame(gene = g, AUC = round(auc_val, 4)))
  }
}
print(paper_auc)
write.csv(paper_auc, "results/tables/paper_genes_auc.csv", row.names = FALSE)

cat("\nOrtalama AUC (makale genes):",
    round(mean(paper_auc$AUC), 4), "\n")
cat("Paper AUC range: 0.959 - 0.995\n")

# --- 11. Ozet ---
cat("\n=== OZET ===\n")
cat("Lasso gene count    :", nrow(lasso_selected), "\n")
cat("RF top 20 gene count:", length(rf_top20), "\n")
cat("Our selections      :", paste(final_genes, collapse = ", "), "\n")
cat("Paper genes (AUC)   :\n")
print(paper_auc)

cat("\nSaved:\n")
cat("  -> results/tables/characteristic_genes.csv\n")
cat("  -> results/tables/auc_values.csv\n")
cat("  -> results/tables/lasso_genes.csv\n")
cat("  -> results/tables/rf_importance.csv\n")
cat("  -> results/figures/roc_curves.png\n")
cat("  -> results/figures/rf_importance.png\n")
