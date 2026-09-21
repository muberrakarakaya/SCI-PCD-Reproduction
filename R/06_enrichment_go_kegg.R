# ============================================================
# 06_enrichment_go_kegg.R
# GO ve KEGG zenginlestirme analizi
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. PCD kesisim genlerini yukle ---
cat("PCD kesisim genleri yukleniyor...\n")
pcd_up <- read.csv("results/tables/pcd_intersect_up.csv")$gene
cat("Toplam gen:", length(pcd_up), "\n")

# --- 2. Sembol -> Entrez ID donusumu ---
cat("Entrez ID donusumu...\n")
entrez <- bitr(pcd_up,
               fromType = "SYMBOL",
               toType   = "ENTREZID",
               OrgDb    = org.Mm.eg.db)
cat("Donusturulen gen sayisi:", nrow(entrez), "\n")

# --- 3. GO zenginlestirme (BP, MF, CC) ---
cat("\nGO zenginlestirme...\n")

ego_bp <- enrichGO(gene          = entrez$ENTREZID,
                   OrgDb         = org.Mm.eg.db,
                   ont           = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.2,
                   readable      = TRUE)

ego_mf <- enrichGO(gene          = entrez$ENTREZID,
                   OrgDb         = org.Mm.eg.db,
                   ont           = "MF",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.2,
                   readable      = TRUE)

ego_cc <- enrichGO(gene          = entrez$ENTREZID,
                   OrgDb         = org.Mm.eg.db,
                   ont           = "CC",
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.2,
                   readable      = TRUE)

cat("GO-BP:", nrow(as.data.frame(ego_bp)), "terim\n")
cat("GO-MF:", nrow(as.data.frame(ego_mf)), "terim\n")
cat("GO-CC:", nrow(as.data.frame(ego_cc)), "terim\n")

# --- 4. KEGG zenginlestirme ---
cat("\nKEGG zenginlestirme...\n")
ekegg <- enrichKEGG(gene         = entrez$ENTREZID,
                    organism     = "mmu",
                    pvalueCutoff = 0.05,
                    pAdjustMethod = "BH")
if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  ekegg <- setReadable(ekegg, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  cat("KEGG:", nrow(as.data.frame(ekegg)), "yolak\n")
} else {
  cat("KEGG: sonuc yok\n")
}

# --- 5. Sonuclari kaydet ---
write.csv(as.data.frame(ego_bp), "results/tables/go_bp.csv",  row.names = FALSE)
write.csv(as.data.frame(ego_mf), "results/tables/go_mf.csv",  row.names = FALSE)
write.csv(as.data.frame(ego_cc), "results/tables/go_cc.csv",  row.names = FALSE)
if (exists("ekegg") && !is.null(ekegg)) {
  write.csv(as.data.frame(ekegg), "results/tables/kegg.csv", row.names = FALSE)
}

# --- 6. Dotplot gorselleri ---
cat("\nGorseller olusturuluyor...\n")

# GO-BP
if (nrow(as.data.frame(ego_bp)) > 0) {
  p1 <- dotplot(ego_bp, showCategory = 15) +
    ggtitle("GO - Biological Process") +
    theme(axis.text.y = element_text(size = 9))
  ggsave("results/figures/go_bp_dotplot.png", p1,
         width = 10, height = 7, dpi = 100)
}

# GO-MF
if (nrow(as.data.frame(ego_mf)) > 0) {
  p2 <- dotplot(ego_mf, showCategory = 15) +
    ggtitle("GO - Molecular Function") +
    theme(axis.text.y = element_text(size = 9))
  ggsave("results/figures/go_mf_dotplot.png", p2,
         width = 10, height = 7, dpi = 100)
}

# GO-CC
if (nrow(as.data.frame(ego_cc)) > 0) {
  p3 <- dotplot(ego_cc, showCategory = 15) +
    ggtitle("GO - Cellular Component") +
    theme(axis.text.y = element_text(size = 9))
  ggsave("results/figures/go_cc_dotplot.png", p3,
         width = 10, height = 7, dpi = 100)
}

# KEGG
if (exists("ekegg") && !is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  p4 <- dotplot(ekegg, showCategory = 15) +
    ggtitle("KEGG Pathways") +
    theme(axis.text.y = element_text(size = 9))
  ggsave("results/figures/kegg_dotplot.png", p4,
         width = 10, height = 7, dpi = 100)
}

# --- 7. Ozet ---
cat("\n=== En Anlamli GO-BP Terimleri ===\n")
if (nrow(as.data.frame(ego_bp)) > 0) {
  print(head(as.data.frame(ego_bp)[, c("Description", "p.adjust")], 10))
}

cat("\n=== En Anlamli KEGG Yolaklari ===\n")
if (exists("ekegg") && !is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  print(head(as.data.frame(ekegg)[, c("Description", "p.adjust")], 10))
}

cat("\nKaydedildi:\n")
cat("  -> results/tables/go_bp.csv, go_mf.csv, go_cc.csv\n")
cat("  -> results/tables/kegg.csv\n")
cat("  -> results/figures/go_bp_dotplot.png vb.\n")
