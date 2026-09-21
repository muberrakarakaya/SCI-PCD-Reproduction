# ============================================================
# 10_correlation_gsea.R
# Characteristic gene correlation + GSEA
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
  library(pheatmap)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Veri ---
cat("Loading data...\n")
expr_sym <- readRDS("data/processed/expr_symbols.rds")
meta     <- readRDS("data/processed/meta_bulk.rds")

paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
paper_genes <- intersect(paper_genes, rownames(expr_sym))
cat("Characteristic genes:", paste(paper_genes, collapse = ", "), "\n")

# --- 2. Tum genlerle korelasyon ---
cat("Calculating correlation...\n")
cor_list <- list()
for (g in paper_genes) {
  cors <- apply(expr_sym, 1, function(x) {
    cor(x, expr_sym[g, ], method = "spearman")
  })
  cor_list[[g]] <- sort(cors, decreasing = TRUE)
}

# Top 50 pozitif correlated genes kaydet
top50 <- unique(unlist(lapply(cor_list, function(x) head(names(x), 50))))
cat("Top 50 correlated gene count:", length(top50), "\n")

write.csv(
  data.frame(gene = top50),
  "results/tables/top50_correlated.csv",
  row.names = FALSE
)

# --- 3. Top50 genes heatmap ---
top50_expr <- expr_sym[top50, ]
top50_cor <- cor(t(top50_expr), method = "spearman")

png("results/figures/correlation_heatmap.png",
    width = 1200, height = 1000, res = 100)
pheatmap(top50_cor,
         show_rownames = FALSE,
         show_colnames = FALSE,
         main = "Top 50 Correlated Genes - Correlation Heatmap",
         color = colorRampPalette(c("blue", "white", "red"))(50))
dev.off()

# --- 4. GSEA: Her characteristic gen for ---
cat("\n=== GSEA Analizi ===\n")

# Tum genes korelasyona gore sirala
for (g in paper_genes) {
  cat("\n>>> GSEA:", g, "\n")
  
  # Correlation-ranked gene list
  gene_ranks <- cor_list[[g]]
  
  # Entrez ID donusumu
  ranks_df <- data.frame(
    symbol = names(gene_ranks),
    cor    = as.numeric(gene_ranks)
  )
  
  entrez_map <- tryCatch({
    bitr(ranks_df$symbol,
         fromType = "SYMBOL",
         toType   = "ENTREZID",
         OrgDb    = org.Mm.eg.db)
  }, error = function(e) NULL)
  
  if (is.null(entrez_map) || nrow(entrez_map) < 10) {
    cat("   Insufficient genes, skipping.\n"); next
  }
  
  ranks_df <- merge(ranks_df, entrez_map, by.x = "symbol", by.y = "SYMBOL")
  gene_list <- setNames(ranks_df$cor, ranks_df$ENTREZID)
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # GSEA
  gsea_res <- tryCatch({
    gseGO(geneList      = gene_list,
          OrgDb         = org.Mm.eg.db,
          ont           = "BP",
          minGSSize     = 10,
          maxGSSize     = 500,
          pvalueCutoff  = 0.05,
          verbose       = FALSE)
  }, error = function(e) NULL)
  
  if (is.null(gsea_res) || nrow(as.data.frame(gsea_res)) == 0) {
    cat("   GSEA result yok.\n"); next
  }
  
  gsea_df <- as.data.frame(gsea_res)
  write.csv(gsea_df,
            paste0("results/tables/gsea_", g, ".csv"),
            row.names = FALSE)
  
  cat("   Significant pathway count:", nrow(gsea_df), "\n")
  cat("   Top 5:\n")
  print(head(gsea_df[, c("Description", "NES", "p.adjust")], 5))
}

# --- 5. Ozet ---
cat("\n=== OZET ===\n")
cat("Top 50 correlated gen:", length(top50), "\n")
cat("GSEA completed.\n")

cat("\nSaved:\n")
cat("  -> results/tables/top50_correlated.csv\n")
cat("  -> results/tables/gsea_*.csv\n")
cat("  -> results/figures/correlation_heatmap.png\n")
