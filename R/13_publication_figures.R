# ============================================================
# 13_publication_figures.R
# Yayin kalitesinde figurler (300 DPI)
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(pROC)
  library(glmnet)
  library(randomForest)
  library(cowplot)
  library(VennDiagram)
  library(grid)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

OUT <- "results/publication"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Veri yukleme
# ============================================================
cat("Veri yukleniyor...\n")
expr_combat <- readRDS("data/processed/expr_combat.rds")
expr_sym    <- readRDS("data/processed/expr_symbols.rds")
meta        <- readRDS("data/processed/meta_bulk.rds")
deg_all     <- read.csv("results/tables/deg_all.csv", row.names = 1)
pcd_up      <- read.csv("results/tables/pcd_intersect_up.csv")$gene

# DEG sembol tablosu
deg_up_sym <- read.csv("results/tables/deg_up_symbols.csv", row.names = 1)
deg_up_symbols <- unique(na.omit(deg_up_sym$symbol))

# ============================================================
# FIGURE 3: Bulk PCA + Volcano + Heatmap
# ============================================================
cat("\n=== Fig3: PCA + Volcano ===\n")

# 3A: PCA
pca_res <- prcomp(t(expr_combat), scale. = TRUE)
pca_df <- data.frame(
  PC1     = pca_res$x[, 1],
  PC2     = pca_res$x[, 2],
  group   = meta$group,
  dataset = meta$dataset
)

var_expl <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)

p3a <- ggplot(pca_df, aes(PC1, PC2, color = group, shape = dataset)) +
  geom_point(size = 4, alpha = 0.85) +
  stat_ellipse(level = 0.68, linetype = 2, linewidth = 0.6) +
  scale_color_manual(values = c("Control" = "#4575b4", "SCI" = "#d73027")) +
  scale_shape_manual(values = c("GSE5296" = 16, "GSE47681" = 17)) +
  theme_bw(base_size = 13) +
  theme(legend.position = "right",
        panel.grid.minor = element_blank()) +
  labs(title = "A) PCA (batch-corrected)",
       x = paste0("PC1 (", var_expl[1], "%)"),
       y = paste0("PC2 (", var_expl[2], "%)"))

# 3B: Volcano (iyilestirilmis)
deg_all$color <- "NS"
deg_all$color[deg_all$adj.P.Val < 0.05 & deg_all$logFC >  1] <- "Up"
deg_all$color[deg_all$adj.P.Val < 0.05 & deg_all$logFC < -1] <- "Down"

# 5 karakteristik geni etiketle
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
probe_map <- readRDS("data/processed/expr_symbols.rds")
deg_all$symbol <- NA
# expr_symbols kullanarak sembol ekle (yaklasik)

top_up   <- head(deg_all[order(-deg_all$logFC), ], 10)
top_down <- head(deg_all[order(deg_all$logFC), ], 5)
top_labels <- rbind(top_up, top_down)
top_labels$gene <- rownames(top_labels)

p3b <- ggplot(deg_all, aes(logFC, -log10(adj.P.Val), color = color)) +
  geom_point(alpha = 0.5, size = 1.3) +
  scale_color_manual(values = c("Up" = "#d73027", "Down" = "#4575b4", "NS" = "grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = 2, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, color = "black", linewidth = 0.4) +
  geom_text_repel(data = top_labels, aes(label = gene),
                  size = 3, max.overlaps = 20, box.padding = 0.4,
                  segment.color = "grey50") +
  theme_bw(base_size = 13) +
  theme(legend.position = "top", panel.grid.minor = element_blank()) +
  labs(title = "B) Volcano Plot",
       x = expression(log[2]~"Fold Change"),
       y = expression(-log[10]~"(adjusted P)"))

# Fig3 A+B birlestir
fig3_ab <- plot_grid(p3a, p3b, ncol = 2, labels = c("", ""), align = "h")
ggsave(file.path(OUT, "Fig3_AB.png"), fig3_ab,
       width = 14, height = 5.5, dpi = 300)
ggsave(file.path(OUT, "Fig3A_PCA.png"), p3a, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(OUT, "Fig3B_Volcano.png"), p3b, width = 7, height = 5.5, dpi = 300)

# 3C: Top 50 DEG heatmap
cat("   Fig3C: Heatmap...\n")
top50_idx <- order(deg_all$adj.P.Val)[1:50]
top50_expr <- expr_combat[rownames(deg_all)[top50_idx], ]

annotation_col <- data.frame(
  Group   = meta$group,
  Dataset = meta$dataset,
  row.names = colnames(top50_expr)
)
ann_colors <- list(
  Group   = c("Control" = "#4575b4", "SCI" = "#d73027"),
  Dataset = c("GSE5296" = "#1b9e77", "GSE47681" = "#d95f02")
)

png(file.path(OUT, "Fig3C_Heatmap_Top50DEG.png"),
    width = 9, height = 9, units = "in", res = 300)
pheatmap(top50_expr,
         annotation_col    = annotation_col,
         annotation_colors = ann_colors,
         show_rownames     = FALSE,
         show_colnames     = FALSE,
         scale             = "row",
         cluster_cols      = TRUE,
         cluster_rows      = TRUE,
         color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         main              = "C) Top 50 DEG Heatmap",
         fontsize          = 10)
dev.off()

# ============================================================
# FIGURE 5: Venn Diagram
# ============================================================
cat("\n=== Fig5: Venn (DEG ∩ PCD) ===\n")

pcd_all <- c(
  "Bax","Bak1","Bcl2","Bcl2l1","Casp3","Casp7","Casp8","Casp9",
  "Fas","Fasl","Tnf","Tnfrsf1a","Tp53","Bid","Bad","Bbc3",
  "Ripk1","Ripk3","Mlkl","Zbp1",
  "Nlrp3","Pycard","Casp1","Casp4","Gsdmd","Il1b","Il18",
  "Gpx4","Acsl4","Fth1","Ftl1","Slc7a11","Nfe2l2","Hmox1",
  "Map1lc3b","Becn1","Atg5","Atg7","Sqstm1","Ulk1",
  "Ctsd","Ctsb","Ctsl","Ctsz","Ctsc","Ctsf","Ctsh","Ctss",
  "Abca1","Abcg1","Abcb1","Cst7","Cstb","Cst3","Csta",
  "Cybb","Cyba","Ncf1","Ncf2","Ncf4"
)

png(file.path(OUT, "Fig5_Venn_DEG_PCD.png"),
    width = 7, height = 6, units = "in", res = 300)
grid.newpage()
draw.pairwise.venn(
  area1 = length(deg_up_symbols),
  area2 = length(pcd_all),
  cross.area = length(intersect(deg_up_symbols, pcd_all)),
  category = c("DEG Up", "PCD genes"),
  fill = c("#d73027", "#4575b4"),
  alpha = 0.5,
  cat.pos = c(0, 0),
  cat.dist = c(0.05, 0.05),
  cex = 1.5,
  cat.cex = 1.3
)
dev.off()

# ============================================================
# FIGURE 6: PCD kesisim genleri heatmap + boxplot
# ============================================================
cat("\n=== Fig6: PCD kesisim genleri ===\n")

target_in_sym <- intersect(pcd_up, rownames(expr_sym))
cat("   Islenecek gen:", length(target_in_sym), "\n")

if (length(target_in_sym) > 0) {
  deg_expr <- expr_sym[target_in_sym, ]
  
  annotation_col2 <- data.frame(
    Group = meta$group,
    row.names = colnames(deg_expr)
  )
  
  # 6A: Heatmap
  png(file.path(OUT, "Fig6A_Heatmap_PCDgenes.png"),
      width = 8, height = 10, units = "in", res = 300)
  pheatmap(deg_expr,
           annotation_col    = annotation_col2,
           annotation_colors = list(Group = c("Control" = "#4575b4", "SCI" = "#d73027")),
           show_rownames     = TRUE,
           show_colnames     = FALSE,
           scale             = "row",
           cluster_cols      = TRUE,
           cluster_rows      = TRUE,
           color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
           main              = paste0("PCD Intersection Genes (n=", length(target_in_sym), ")"),
           fontsize          = 11)
  dev.off()
  
  # 6B: Boxplot
  if_df <- data.frame(
    sample = colnames(deg_expr),
    group  = meta$group,
    t(deg_expr)
  )
  if_long <- reshape2::melt(if_df, id.vars = c("sample", "group"),
                            variable.name = "gene", value.name = "expr")
  
  p6b <- ggplot(if_long, aes(x = gene, y = expr, fill = group)) +
    geom_boxplot(outlier.size = 0.4) +
    scale_fill_manual(values = c("Control" = "#4575b4", "SCI" = "#d73027")) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 9),
          legend.position = "top") +
    labs(title = "B) PCD Intersection Genes",
         x = "", y = expression(log[2]~"Expression"))
  
  ggsave(file.path(OUT, "Fig6B_Boxplot_PCDgenes.png"), p6b,
         width = 12, height = 6, dpi = 300)
}

# ============================================================
# FIGURE 8: ML figurleri
# ============================================================
cat("\n=== Fig8: ML figurleri ===\n")

X <- t(expr_sym[target_in_sym, ])
y <- factor(meta$group, levels = c("Control", "SCI"))

# 8A: Lasso CV
cvfit <- cv.glmnet(as.matrix(X), as.numeric(y) - 1,
                   family = "binomial", alpha = 1, nfolds = 10)

png(file.path(OUT, "Fig8A_LassoCV.png"),
    width = 7, height = 5, units = "in", res = 300)
plot(cvfit, main = "A) Lasso Cross-Validation")
dev.off()

# 8B: RF importance
rf_model <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
imp <- importance(rf_model)
gini_col <- grep("MeanDecreaseGini", colnames(imp), value = TRUE)
imp_df <- data.frame(gene = rownames(imp), importance = imp[, gini_col])
imp_df <- imp_df[order(-imp_df$importance), ]

p8b <- ggplot(head(imp_df, 15),
              aes(x = reorder(gene, importance), y = importance)) +
  geom_bar(stat = "identity", fill = "#4575b4", alpha = 0.85) +
  coord_flip() +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(title = "B) Random Forest Importance",
       x = "", y = "MeanDecreaseGini")
ggsave(file.path(OUT, "Fig8B_RF_Importance.png"), p8b,
       width = 7, height = 5.5, dpi = 300)

# 8C: Venn Lasso ∩ RF
lasso_coef <- coef(cvfit, s = "lambda.min")
lasso_genes <- rownames(lasso_coef)[-1][as.numeric(lasso_coef)[-1] != 0]
rf_genes <- head(imp_df$gene, 10)

png(file.path(OUT, "Fig8C_Venn_Lasso_RF.png"),
    width = 7, height = 6, units = "in", res = 300)
grid.newpage()
draw.pairwise.venn(
  area1 = length(lasso_genes),
  area2 = length(rf_genes),
  cross.area = length(intersect(lasso_genes, rf_genes)),
  category = c("Lasso", "Random Forest"),
  fill = c("#4575b4", "#d73027"),
  alpha = 0.5,
  cat.pos = c(0, 0),
  cat.dist = c(0.05, 0.05),
  cex = 1.5,
  cat.cex = 1.3
)
dev.off()

# 8D: ROC egrisi (IYILESTIRILMIS)
paper_final <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
paper_final <- intersect(paper_final, colnames(X))

roc_data <- data.frame()
auc_summary <- data.frame()

for (g in paper_final) {
  r <- roc(y, X[, g], quiet = TRUE)
  roc_data <- rbind(roc_data, data.frame(
    Specificity = rev(r$specificities),
    Sensitivity = rev(r$sensitivities),
    Gene = g
  ))
  auc_summary <- rbind(auc_summary, data.frame(
    Gene = g, AUC = round(as.numeric(auc(r)), 3)
  ))
}

# AUC'ye gore etiket sirala
auc_summary <- auc_summary[order(-auc_summary$AUC), ]
roc_data$Gene <- factor(roc_data$Gene, levels = auc_summary$Gene)

gene_colors <- c(
  "Ctsd"  = "#E41A1C",
  "Abca1" = "#377EB8",
  "Cst7"  = "#4DAF4A",
  "Ctsb"  = "#984EA3",
  "Cybb"  = "#FF7F00"
)

legend_labels <- paste0(auc_summary$Gene, " (AUC = ", auc_summary$AUC, ")")

p8d <- ggplot(roc_data, aes(x = 1 - Specificity, y = Sensitivity, color = Gene)) +
  geom_line(linewidth = 1.3) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "grey50") +
  scale_color_manual(values = gene_colors, labels = legend_labels) +
  theme_bw(base_size = 13) +
  theme(legend.position = c(0.72, 0.22),
        legend.background = element_rect(fill = "white", color = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.grid.minor = element_blank()) +
  labs(title = "D) ROC Curves - 5 Characteristic Genes",
       x = "1 - Specificity", y = "Sensitivity") +
  coord_equal()

ggsave(file.path(OUT, "Fig8D_ROC_Curves.png"), p8d,
       width = 7, height = 7, dpi = 300)

# ============================================================
# FIGURE 9: Immune infiltration
# ============================================================
cat("\n=== Fig9: Immune infiltration ===\n")

immune_df <- read.csv("results/tables/immune_scores.csv")
immune_long <- reshape2::melt(immune_df, id.vars = c("sample", "group"),
                              variable.name = "cell_type", value.name = "score")

p9a <- ggplot(immune_long, aes(x = cell_type, y = score, fill = group)) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = c("Control" = "#4575b4", "SCI" = "#d73027")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank(),
        legend.position = "top") +
  labs(title = "A) Immune Cell Infiltration (ssGSEA)",
       x = "", y = "ssGSEA Score")
ggsave(file.path(OUT, "Fig9A_Immune_Boxplot.png"), p9a,
       width = 13, height = 6, dpi = 300)

# 9B: Correlation heatmap
cor_mat <- read.csv("results/tables/immune_correlation.csv", row.names = 1)
cor_long <- reshape2::melt(as.matrix(cor_mat),
                           varnames = c("gene", "cell_type"),
                           value.name = "correlation")

p9b <- ggplot(cor_long, aes(x = cell_type, y = gene, fill = correlation)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, limits = c(-1, 1),
                       name = "Spearman") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(title = "B) Gene-Immune Cell Correlation",
       x = "", y = "") +
  geom_text(aes(label = round(correlation, 2)), size = 2.5, color = "black")

ggsave(file.path(OUT, "Fig9B_Immune_Correlation.png"), p9b,
       width = 11, height = 4, dpi = 300)

# ============================================================
# FIGURE 10: Korelasyon heatmap (IYILESTIRILMIS)
# ============================================================
cat("\n=== Fig10: Korelasyon heatmap ===\n")

top50 <- read.csv("results/tables/top50_correlated.csv")$gene
top50 <- intersect(top50, rownames(expr_sym))

if (length(top50) >= 10) {
  top_expr <- expr_sym[top50, ]
  top_cor  <- cor(t(top_expr), method = "spearman")
  
  png(file.path(OUT, "Fig10_Correlation_Heatmap.png"),
      width = 10, height = 10, units = "in", res = 300)
  pheatmap(top_cor,
           show_rownames     = FALSE,
           show_colnames     = FALSE,
           main              = paste0("Top ", length(top50), " Correlated Genes"),
           color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
           fontsize          = 10)
  dev.off()
}

# ============================================================
# FIGURE 11: GSEA
# ============================================================
cat("\n=== Fig11: GSEA ===\n")

gsea_files <- list.files("results/tables", pattern = "^gsea_", full.names = TRUE)

for (f in gsea_files) {
  g <- gsub(".*gsea_(.*)\\.csv", "\\1", f)
  gsea_df <- read.csv(f)
  
  up   <- head(gsea_df[order(-gsea_df$NES), ], 10)
  down <- head(gsea_df[order(gsea_df$NES), ], 10)
  top20 <- rbind(up, down)
  top20$Description <- factor(top20$Description,
                               levels = top20$Description[order(top20$NES)])
  
  p <- ggplot(top20, aes(x = NES, y = Description, fill = NES > 0)) +
    geom_bar(stat = "identity", alpha = 0.85) +
    scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#4575b4"),
                      labels = c("TRUE" = "Activated", "FALSE" = "Suppressed")) +
    theme_bw(base_size = 10) +
    theme(axis.text.y = element_text(size = 7),
          legend.position = "top",
          legend.title = element_blank(),
          panel.grid.minor = element_blank()) +
    labs(title = paste0("GSEA - ", g),
         x = "Normalized Enrichment Score", y = "")
  
  ggsave(file.path(OUT, paste0("Fig11_GSEA_", g, ".png")), p,
         width = 9, height = 6, dpi = 300)
}

# ============================================================
# OZET
# ============================================================
cat("\n=== TAMAMLANDI ===\n")
n_fig <- length(list.files(OUT, pattern = "\\.png$"))
cat("Toplam figur:", n_fig, "\n")
cat("Konum       :", OUT, "\n")
