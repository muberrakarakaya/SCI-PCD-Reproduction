# ============================================================
# 05_pcd_intersection_gsva.R
# PCD gene set intersection + GSVA scoring
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(GEOquery)
  library(GSVA)
  library(limma)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Probe ID -> Gene Symbol conversion ---
cat("Loading platform annotation...\n")
gpl_file <- "data/raw/GSE5296/GPL1261.soft.gz"
if (!file.exists(gpl_file)) {
  gpl <- getGEO("GPL1261", destdir = "data/raw/GSE5296")
} else {
  gpl <- getGEO(filename = gpl_file)
}
gpl_table <- Table(gpl)

# Probe -> Symbol mapping
probe2symbol <- setNames(
  as.character(gpl_table$`Gene Symbol`),
  as.character(gpl_table$ID)
)
# Clean empty symbols
probe2symbol <- probe2symbol[probe2symbol != "" & !is.na(probe2symbol)]

cat("Total probe-symbol mapping:", length(probe2symbol), "\n")

# --- 2. Load DEG table and add gene symbols ---
cat("Loading DEG table...\n")
deg_up   <- read.csv("results/tables/deg_up.csv",   row.names = 1)
deg_down <- read.csv("results/tables/deg_down.csv", row.names = 1)

deg_up$symbol   <- probe2symbol[rownames(deg_up)]
deg_down$symbol <- probe2symbol[rownames(deg_down)]

# Filter those with symbols
deg_up_symbols   <- unique(na.omit(deg_up$symbol))
deg_down_symbols <- unique(na.omit(deg_down$symbol))

cat("Up symbol count   :", length(deg_up_symbols),   "\n")
cat("Down symbol count :", length(deg_down_symbols), "\n")

# Save symbol-annotated DEG tables
write.csv(deg_up,   "results/tables/deg_up_symbols.csv")
write.csv(deg_down, "results/tables/deg_down_symbols.csv")

# --- 3. PCD gen listesi (Zhang et al. temsili liste) ---
cat("\nPCD gen listesi hazirlaniyor...\n")
pcd_genes <- c(
  # Apoptozis
  "Bax", "Bak1", "Bcl2", "Bcl2l1", "Casp3", "Casp7", "Casp8", "Casp9",
  "Fas", "Fasl", "Tnf", "Tnfrsf1a", "Tp53", "Bid", "Bad", "Bbc3",
  # Nekroptozis
  "Ripk1", "Ripk3", "Mlkl", "Zbp1",
  # Piroptozis
  "Nlrp3", "Pycard", "Casp1", "Casp4", "Gsdmd", "Il1b", "Il18",
  # Ferroptozis
  "Gpx4", "Acsl4", "Fth1", "Ftl1", "Slc7a11", "Nfe2l2", "Hmox1",
  # Otofaji
  "Map1lc3b", "Becn1", "Atg5", "Atg7", "Sqstm1", "Ulk1",
  # Kathepsinler
  "Ctsd", "Ctsb", "Ctsl", "Ctsz", "Ctsc", "Ctsf", "Ctsh", "Ctss",
  # ABC tasiyicilar
  "Abca1", "Abcg1", "Abcb1",
  # Sistein proteaz inhibitorleri
  "Cst7", "Cstb", "Cst3", "Csta",
  # NADPH oksidaz
  "Cybb", "Cyba", "Ncf1", "Ncf2", "Ncf4",
  # Diger PCD
  "Bcl10", "Card9", "Nfkb1", "Rela", "Mapk8", "Mapk9", "Pparg", "Sirt1"
)
pcd_genes <- unique(pcd_genes)
cat("Total PCD genes:", length(pcd_genes), "\n")

# --- 4. Intersection: DEG up ∩ PCD ---
intersect_up   <- intersect(deg_up_symbols,   pcd_genes)
intersect_down <- intersect(deg_down_symbols, pcd_genes)

cat("\n=== Intersection Results ===\n")
cat("DEG up ∩ PCD  :", length(intersect_up),   "gen\n")
cat("   ", paste(intersect_up, collapse = ", "), "\n")
cat("DEG down ∩ PCD:", length(intersect_down), "gen\n")
cat("   ", paste(intersect_down, collapse = ", "), "\n")
cat("\nPaper target: 22 up, 0 down\n")

write.csv(data.frame(gene = intersect_up),
          "results/tables/pcd_intersect_up.csv", row.names = FALSE)
write.csv(data.frame(gene = intersect_down),
          "results/tables/pcd_intersect_down.csv", row.names = FALSE)

# --- 5. Prepare matrix for GSVA ---
cat("\nGSVA hazirligi...\n")
expr_combat <- readRDS("data/processed/expr_combat.rds")
meta        <- readRDS("data/processed/meta_bulk.rds")

# Convert probe IDs to symbols
expr_symbols <- probe2symbol[rownames(expr_combat)]
keep <- !is.na(expr_symbols) & expr_symbols != ""
expr_sym <- expr_combat[keep, ]
rownames(expr_sym) <- expr_symbols[keep]

# If multiple probes per symbol, take max
expr_sym <- limma::avereps(expr_sym, ID = rownames(expr_sym))

cat("Sembol ekspresyon matrisi:", nrow(expr_sym), "x", ncol(expr_sym), "\n")

# Convert PCD gene set to GSVA format
pcd_in_expr <- intersect(pcd_genes, rownames(expr_sym))
cat("Ekspresyonda bulunan PCD geni:", length(pcd_in_expr), "\n")

# --- 6. GSVA scoring ---
cat("GSVA skorlamasi...\n")
pcd_list <- list(PCD = pcd_in_expr)

gsva_scores <- gsva(
  gsvaParam(expr_sym, pcd_list, kcdf = "Gaussian"),
  verbose = FALSE
)
# --- 7. Grup karsilastirmasi ---
pcd_score <- data.frame(
  sample  = colnames(gsva_scores),
  score   = as.numeric(gsva_scores[1, ]),
  group   = meta$group,
  dataset = meta$dataset
)

cat("\n=== GSVA Skor Ozeti ===\n")
print(tapply(pcd_score$score, pcd_score$group, summary))

wt <- wilcox.test(score ~ group, data = pcd_score)
cat("\nWilcoxon p-value:", format(wt$p.value, digits = 4), "\n")

# --- 8. Boxplot ---
png("results/figures/gsva_pcd_boxplot.png", width = 700, height = 500, res = 100)
boxplot(score ~ group, data = pcd_score,
        col = c("lightblue", "salmon"),
        main = "PCD GSVA Score: Control vs SCI",
        ylab = "GSVA Score", xlab = "",
        pch = 20)
stripchart(score ~ group, data = pcd_score,
           method = "jitter", pch = 20, col = "black",
           vertical = TRUE, add = TRUE)
legend("topright",
       legend = paste("p =", format(wt$p.value, digits = 3)),
       bty = "n")
dev.off()

# --- 9. Kaydet ---
write.csv(pcd_score, "results/tables/gsva_pcd_scores.csv", row.names = FALSE)
saveRDS(gsva_scores, "data/processed/gsva_pcd_scores.rds")
saveRDS(expr_sym,    "data/processed/expr_symbols.rds")

cat("\nSaved:\n")
cat("  -> results/tables/pcd_intersect_up.csv\n")
cat("  -> results/tables/pcd_intersect_down.csv\n")
cat("  -> results/tables/gsva_pcd_scores.csv\n")
cat("  -> results/figures/gsva_pcd_boxplot.png\n")
