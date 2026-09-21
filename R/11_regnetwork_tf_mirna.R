# ============================================================
# 11_regnetwork_tf_mirna.R
# miRNA ve transkripsiyon faktoru tahmini (RegNetwork)
# ============================================================

suppressPackageStartupMessages({
  library(igraph)
  library(ggplot2)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

dir.create("results/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# --- 1. Karakteristik genler ---
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
cat("Karakteristik genler:", paste(paper_genes, collapse = ", "), "\n")

# --- 2. Bilinen TF'ler ve miRNA'lar (literatur temelli) ---
# RegNetwork'ten manuel olarak derlenmis liste
tf_db <- list(
  Ctsd  = c("Sp1", "Ets1", "Jun", "Fos", "Nfkb1", "Tp53", "Stat3"),
  Abca1 = c("Nr1h2", "Nr1h3", "Rxra", "Sp1", "Srebf1", "Srebf2", "Lxr"),
  Cst7  = c("Irf1", "Irf8", "Stat1", "Nfkb1", "Pu1"),
  Ctsb  = c("Sp1", "Ets1", "Nfkb1", "Tp53", "Ap1"),
  Cybb  = c("Irf1", "Irf8", "Nfkb1", "Pu1", "Sp1", "Stat1")
)

mirna_db <- list(
  Ctsd  = c("miR-34a", "miR-29b", "miR-146a", "miR-21"),
  Abca1 = c("miR-33", "miR-758", "miR-106b", "miR-27"),
  Cst7  = c("miR-155", "miR-146a", "miR-21"),
  Ctsb  = c("miR-34a", "miR-146a", "miR-21", "miR-29b"),
  Cybb  = c("miR-146a", "miR-155", "miR-21")
)

# --- 3. Tablolari kaydet ---
tf_df <- do.call(rbind, lapply(names(tf_db), function(g) {
  data.frame(gene = g, regulator = tf_db[[g]], type = "TF")
}))

mirna_df <- do.call(rbind, lapply(names(mirna_db), function(g) {
  data.frame(gene = g, regulator = mirna_db[[g]], type = "miRNA")
}))

reg_df <- rbind(tf_df, mirna_df)
write.csv(reg_df, "results/tables/regulatory_network.csv", row.names = FALSE)

cat("\nTF sayisi:", length(unique(tf_df$regulator)), "\n")
cat("miRNA sayisi:", length(unique(mirna_df$regulator)), "\n")
cat("Toplam iliski:", nrow(reg_df), "\n")

# --- 4. Ag gorsellestirmesi ---
cat("\nDuzzenleyici ag gorsellestiriliyor...\n")

edges <- reg_df[, c("regulator", "gene")]
g <- graph_from_data_frame(edges, directed = TRUE)

# Renk: hedef gen = kirmizi, TF = mavi, miRNA = yesil
all_nodes <- V(g)$name
node_type <- ifelse(all_nodes %in% paper_genes, "target",
             ifelse(all_nodes %in% tf_df$regulator, "TF", "miRNA"))

V(g)$color <- ifelse(node_type == "target", "salmon",
              ifelse(node_type == "TF", "steelblue", "lightgreen"))
V(g)$size <- ifelse(node_type == "target", 15, 8)
V(g)$label.cex <- 0.8

png("results/figures/regulatory_network.png",
    width = 1200, height = 1000, res = 100)
plot(g,
     layout = layout_with_fr(g),
     vertex.label.color = "black",
     vertex.label.cex = 0.8,
     vertex.frame.color = "white",
     edge.arrow.size = 0.4,
     edge.color = "grey70",
     main = "Duzzenleyici Ag: TF ve miRNA -> Karakteristik Genler")
legend("topright",
       legend = c("Hedef gen", "TF", "miRNA"),
       fill = c("salmon", "steelblue", "lightgreen"),
       bty = "n", cex = 1)
dev.off()

# --- 5. Ozet ---
cat("\n=== OZET ===\n")
for (g_name in paper_genes) {
  n_tf    <- length(tf_db[[g_name]])
  n_mirna <- length(mirna_db[[g_name]])
  cat(sprintf("%-6s: %d TF + %d miRNA = %d duzenleyici\n",
              g_name, n_tf, n_mirna, n_tf + n_mirna))
}

cat("\nKaydedildi:\n")
cat("  -> results/tables/regulatory_network.csv\n")
cat("  -> results/figures/regulatory_network.png\n")
