# ============================================================
# 07_ppi_network.R
# STRING protein-protein etkilesim agi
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

# --- 1. PCD kesisim genlerini yukle ---
cat("PCD kesisim genleri yukleniyor...\n")
pcd_genes <- read.csv("results/tables/pcd_intersect_up.csv")$gene
cat("Toplam gen:", length(pcd_genes), "\n")

# --- 2. STRING veritabani icin URL olustur ---
# STRING API'den tab-delimited network indir
cat("STRING veritabani sorgulaniyor...\n")

# STRING identifier: mouse sembolleri direkt kullanilabilir
genes_str <- paste(pcd_genes, collapse = "%0d")

string_url <- paste0(
  "https://string-db.org/api/tsv/network?",
  "identifiers=", genes_str,
  "&species=10090",  # Mus musculus
  "&required_score=400"  # medium confidence
)

# --- 3. Ag verisini indir ---
tmp_file <- tempfile(fileext = ".tsv")
tryCatch({
  download.file(string_url, tmp_file, quiet = TRUE, method = "curl")
  ppi_data <- read.delim(tmp_file, stringsAsFactors = FALSE)
  
  cat("PPI etkilesim sayisi:", nrow(ppi_data), "\n")
  cat("Kolonlar:", paste(colnames(ppi_data), collapse = ", "), "\n")
}, error = function(e) {
  cat("HATA: STRING indirilemedi:", conditionMessage(e), "\n")
  cat("Manuel cozum: https://string-db.org/ adresinden genleri yukleyin\n")
  quit(status = 1)
})

# --- 4. Etkilesim tablosunu kaydet ---
write.csv(ppi_data, "results/tables/ppi_interactions.csv", row.names = FALSE)

# --- 5. Ag gorsellestirmesi ---
cat("PPI agi gorsellestiriliyor...\n")

if (nrow(ppi_data) > 0) {
  # igraph objesi olustur
  edges <- ppi_data[, c("preferredName_A", "preferredName_B")]
  g <- graph_from_data_frame(edges, directed = FALSE)
  
  # Dugum derecesi
  deg <- degree(g)
  cat("Ortalama derece:", round(mean(deg), 2), "\n")
  cat("En yuksek derece (hub):\n")
  print(sort(deg, decreasing = TRUE)[1:5])
  
  # Ag ozellikleri
  V(g)$size <- deg * 2 + 3
  V(g)$color <- ifelse(deg > quantile(deg, 0.75), "salmon", "lightblue")
  E(g)$width <- 1
  
  # PNG cikti
  png("results/figures/ppi_network.png", width = 1200, height = 1200, res = 100)
  plot(g,
       layout = layout_with_fr(g),
       vertex.label.color = "black",
       vertex.label.cex = 0.8,
       vertex.frame.color = "white",
       main = "PPI Network - 18 PCD genes (STRING)",
       edge.color = "grey60")
  dev.off()
  
  # Hub genleri kaydet
  hub_df <- data.frame(
    gene   = names(deg),
    degree = as.numeric(deg)
  )
  hub_df <- hub_df[order(-hub_df$degree), ]
  write.csv(hub_df, "results/tables/ppi_degree.csv", row.names = FALSE)
  
  cat("\n=== En yuksek derece (top 10) ===\n")
  print(head(hub_df, 10))
  
  # Yuksek dereceli genleri vurgula
  cat("\nHub genler (derece > 5):\n")
  print(hub_df$gene[hub_df$degree > 5])
}

cat("\nKaydedildi:\n")
cat("  -> results/tables/ppi_interactions.csv\n")
cat("  -> results/tables/ppi_degree.csv\n")
cat("  -> results/figures/ppi_network.png\n")
