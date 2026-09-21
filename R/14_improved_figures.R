# ============================================================
# 14_improved_figures.R
# Iyilestirilmis figurler: Korelasyon, Lasso, RF, Venn
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(glmnet)
  library(randomForest)
  library(VennDiagram)
  library(grid)
  library(dplyr)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

OUT <- "results/publication"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

expr_sym <- readRDS("data/processed/expr_symbols.rds")
meta     <- readRDS("data/processed/meta_bulk.rds")
pcd_up   <- read.csv("results/tables/pcd_intersect_up.csv")$gene

# ============================================================
# 1. IYILESTIRILMIS KORELASYON HEATMAP (gen isimleri ile)
# ============================================================
cat("=== Korelasyon Heatmap (iyilestirilmis) ===\n")

top50 <- read.csv("results/tables/top50_correlated.csv")$gene
top50 <- intersect(top50, rownames(expr_sym))

# En onemli 40 geni al (gorsel sadelik icin)
top40 <- top50[1:min(40, length(top50))]
top_expr <- expr_sym[top40, ]
top_cor  <- cor(t(top_expr), method = "spearman")

# Renk paleti (klasik RdBu)
my_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

png(file.path(OUT, "Fig10_Correlation_Heatmap_v2.png"),
    width = 12, height = 11, units = "in", res = 300)
pheatmap(top_cor,
         show_rownames     = TRUE,
         show_colnames     = TRUE,
         cluster_rows      = TRUE,
         cluster_cols      = TRUE,
         fontsize_row      = 8,
         fontsize_col      = 8,
         angle_col         = 90,
         color             = my_colors,
         border_color      = NA,
         main              = paste0("Top ", length(top40), " Correlated Genes (Spearman)"),
         treeheight_row    = 40,
         treeheight_col    = 40)
dev.off()

# Alternatif: Sadece 5 karakteristik geni odakli
cat("   Fig10b: Karakteristik genler + top korele\n")
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
paper_genes <- intersect(paper_genes, rownames(expr_sym))

# Her karakteristik genin en yuksek korele oldugu 5 geni al
cor_with_paper <- list()
for (g in paper_genes) {
  cors <- apply(expr_sym, 1, function(x) cor(x, expr_sym[g, ], method = "spearman"))
  cor_with_paper[[g]] <- names(sort(cors, decreasing = TRUE))[2:6]
}
focus_genes <- unique(c(paper_genes, unlist(cor_with_paper)))

focus_expr <- expr_sym[focus_genes, ]
focus_cor  <- cor(t(focus_expr), method = "spearman")

# Annotation
annotation_row <- data.frame(
  Type = ifelse(rownames(focus_cor) %in% paper_genes, "Characteristic", "Correlated"),
  row.names = rownames(focus_cor)
)

png(file.path(OUT, "Fig10b_Focus_Correlation.png"),
    width = 11, height = 10, units = "in", res = 300)
pheatmap(focus_cor,
         annotation_row    = annotation_row,
         annotation_colors = list(Type = c("Characteristic" = "#d73027",
                                            "Correlated" = "#4575b4")),
         show_rownames     = TRUE,
         show_colnames     = TRUE,
         fontsize_row      = 9,
         fontsize_col      = 9,
         angle_col         = 90,
         color             = my_colors,
         border_color      = "white",
         main              = "5 Karakteristik Gen + Korele Genler",
         treeheight_row    = 30,
         treeheight_col    = 30)
dev.off()

# ============================================================
# 2. IYILESTIRILMIS LASSO CV
# ============================================================
cat("=== Lasso CV (iyilestirilmis) ===\n")

X <- t(expr_sym[pcd_up, ])
y <- factor(meta$group, levels = c("Control", "SCI"))
y_num <- as.numeric(y) - 1

cvfit <- cv.glmnet(as.matrix(X), y_num,
                   family = "binomial", alpha = 1, nfolds = 10)

# CV curve verilerini cikar
cv_df <- data.frame(
  log_lambda = log(cvfit$lambda),
  cvm        = cvfit$cvm,
  cvup       = cvfit$cvup,
  cvlo       = cvfit$cvlo
)

lambda_min_log <- log(cvfit$lambda.min)
lambda_1se_log <- log(cvfit$lambda.1se)

p_lasso <- ggplot(cv_df, aes(x = log_lambda, y = cvm)) +
  geom_ribbon(aes(ymin = cvlo, ymax = cvup), fill = "grey80", alpha = 0.5) +
  geom_line(color = "#d73027", size = 0.8) +
  geom_point(color = "#d73027", size = 1.8) +
  geom_vline(xintercept = lambda_min_log, linetype = 2, color = "blue", size = 0.7) +
  geom_vline(xintercept = lambda_1se_log, linetype = 2, color = "darkgreen", size = 0.7) +
  annotate("text", x = lambda_min_log, y = max(cv_df$cvup) * 0.95,
           label = paste0("lambda.min = ", round(cvfit$lambda.min, 4)),
           hjust = -0.05, size = 3.2, color = "blue") +
  annotate("text", x = lambda_1se_log, y = max(cv_df$cvup) * 0.85,
           label = paste0("lambda.1se = ", round(cvfit$lambda.1se, 4)),
           hjust = -0.05, size = 3.2, color = "darkgreen") +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold")) +
  labs(title = "Lasso Cross-Validation",
       subtitle = paste0("Min CV error: ", round(min(cvfit$cvm), 3)),
       x = expression(-log(lambda)),
       y = "Binomial Deviance")

ggsave(file.path(OUT, "Fig8A_LassoCV_v2.png"), p_lasso,
       width = 8, height = 5.5, dpi = 300)

# Lasso coefficient plot
lasso_coef <- coef(cvfit, s = "lambda.min")
coef_df <- data.frame(
  gene = rownames(lasso_coef)[-1],
  coef = as.numeric(lasso_coef)[-1]
)
coef_df <- coef_df[coef_df$coef != 0, ]
coef_df <- coef_df[order(-abs(coef_df$coef)), ]

p_coef <- ggplot(coef_df, aes(x = reorder(gene, coef), y = coef,
                              fill = coef > 0)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#4575b4"),
                    labels = c("TRUE" = "Positive", "FALSE" = "Negative")) +
  coord_flip() +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        legend.title = element_blank()) +
  labs(title = "Lasso Coefficients",
       x = "", y = "Coefficient")

ggsave(file.path(OUT, "Fig8A_LassoCoef.png"), p_coef,
       width = 7, height = 5, dpi = 300)

# ============================================================
# 3. IYILESTIRILMIS RANDOM FOREST
# ============================================================
cat("=== Random Forest (iyilestirilmis) ===\n")

rf_model <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
imp <- importance(rf_model)
gini_col <- grep("MeanDecreaseGini", colnames(imp), value = TRUE)

imp_df <- data.frame(
  gene = rownames(imp),
  gini = imp[, gini_col]
) %>% arrange(desc(gini))

# Tum genleri goster (18 gen zaten)
p_rf <- ggplot(imp_df, aes(x = reorder(gene, gini), y = gini)) +
  geom_col(fill = "#4575b4", alpha = 0.85, width = 0.7) +
  geom_text(aes(label = round(gini, 2)),
            hjust = -0.15, size = 3, color = "black") +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold")) +
  labs(title = "Random Forest - Gene Importance",
       subtitle = "MeanDecreaseGini (ntree = 500)",
       x = "", y = "MeanDecreaseGini")

ggsave(file.path(OUT, "Fig8B_RF_Importance_v2.png"), p_rf,
       width = 8, height = 6, dpi = 300)

# ============================================================
# 4. IYILESTIRILMIS VENN DIAGRAMLARI
# ============================================================
cat("=== Venn Diagramlari (iyilestirilmis) ===\n")

# 4A: DEG ∩ PCD
deg_up_sym <- read.csv("results/tables/deg_up_symbols.csv", row.names = 1)
deg_up_symbols <- unique(na.omit(deg_up_sym$symbol))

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

n_deg  <- length(deg_up_symbols)
n_pcd  <- length(pcd_all)
n_cross <- length(intersect(deg_up_symbols, pcd_all))

png(file.path(OUT, "Fig5_Venn_v2.png"),
    width = 7, height = 7, units = "in", res = 300)
grid.newpage()
draw.pairwise.venn(
  area1 = n_deg,
  area2 = n_pcd,
  cross.area = n_cross,
  category = c(paste0("DEG Up\n(n=", n_deg, ")"),
               paste0("PCD Genes\n(n=", n_pcd, ")")),
  fill = c("#d73027", "#4575b4"),
  alpha = 0.55,
  cat.pos = c(-30, 30),
  cat.dist = c(0.05, 0.05),
  cex = 2,
  cat.cex = 1.3,
  cat.col = c("#a50f15", "#08519c"),
  scaled = TRUE,
  margin = 0.1
)
grid.text(paste0("Overlap: ", n_cross, " genes"),
          x = 0.5, y = 0.05, gp = gpar(fontsize = 12, fontface = "bold"))
dev.off()

# 4B: Lasso ∩ RF
lasso_genes <- coef_df$gene
rf_top10 <- head(imp_df$gene, 10)
n_lasso <- length(lasso_genes)
n_rf <- length(rf_top10)
n_both <- length(intersect(lasso_genes, rf_top10))

png(file.path(OUT, "Fig8C_Venn_v2.png"),
    width = 7, height = 7, units = "in", res = 300)
grid.newpage()
draw.pairwise.venn(
  area1 = n_lasso,
  area2 = n_rf,
  cross.area = n_both,
  category = c(paste0("Lasso\n(n=", n_lasso, ")"),
               paste0("Random Forest\n(n=", n_rf, ")")),
  fill = c("#4575b4", "#d73027"),
  alpha = 0.55,
  cat.pos = c(-30, 30),
  cat.dist = c(0.05, 0.05),
  cex = 2,
  cat.cex = 1.3,
  cat.col = c("#08519c", "#a50f15"),
  scaled = TRUE,
  margin = 0.1
)
grid.text(paste0("Overlap: ", n_both, " genes: ",
                 paste(intersect(lasso_genes, rf_top10), collapse = ", ")),
          x = 0.5, y = 0.02, gp = gpar(fontsize = 10, fontface = "bold"))
dev.off()

cat("\n=== TAMAMLANDI ===\n")
cat("Yeni figurler:\n")
cat("  -> Fig10_Correlation_Heatmap_v2.png (gen isimleri ile)\n")
cat("  -> Fig10b_Focus_Correlation.png (5 gen + korele)\n")
cat("  -> Fig8A_LassoCV_v2.png (duzeltilmis)\n")
cat("  -> Fig8A_LassoCoef.png (yeni)\n")
cat("  -> Fig8B_RF_Importance_v2.png (tum genler)\n")
cat("  -> Fig5_Venn_v2.png (profesyonel)\n")
cat("  -> Fig8C_Venn_v2.png (profesyonel)\n")
