# ============================================================
# 07_ppi_network.R
# STRING protein-protein interaction agi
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

# --- 1. PCD kesisim genesni load ---
cat("Loading PCD intersection genes...\n")
pcd_genes <- read.csv("results/tables/pcd_intersect_up.csv")$gene
cat("Total genes:", length(pcd_genes), "\n")

# --- 2. Build URL for STRING database ---
# Download tab-delimited network from STRING API
cat("Querying STRING database...\n")

# STRING identifier: mouse symbols can be used directly
genes_str <- paste(pcd_genes, collapse = "%0d")

string_url <- paste0(
  "https://string-db.org/api/tsv/network?",
  "identifiers=", genes_str,
  "&species=10090",  # Mus musculus
  "&required_score=400"  # medium confidence
)

# --- 3. Download network data ---
tmp_file <- tempfile(fileext = ".tsv")
tryCatch({
  download.file(string_url, tmp_file, quiet = TRUE, method = "curl")
  ppi_data <- read.delim(tmp_file, stringsAsFactors = FALSE)
  
  cat("PPI interaction count:", nrow(ppi_data), "\n")
  cat("Kolonlar:", paste(colnames(ppi_data), collapse = ", "), "\n")
}, error = function(e) {
  cat("ERROR: Failed to download STRING:", conditionMessage(e), "\n")
  cat("Manuel cozum: https://string-db.org/ adresinden genes loadyin\n")
  quit(status = 1)
})

# --- 4. Etkilesim tablosunu kaydet ---
write.csv(ppi_data, "results/tables/ppi_interactions.csv", row.names = FALSE)

# --- 5. Ag visuallestirmesi ---
cat("PPI agi being visualized...\n")

if (nrow(ppi_data) > 0) {
  # Create igraph object
  edges <- ppi_data[, c("preferredName_A", "preferredName_B")]
  g <- graph_from_data_frame(edges, directed = FALSE)
  
  # Dugum degreesi
  deg <- degree(g)
  cat("Ortalama degree:", round(mean(deg), 2), "\n")
  cat("Highest degree (hubs):\n")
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
  
  # Hub genes kaydet
  hub_df <- data.frame(
    gene   = names(deg),
    degree = as.numeric(deg)
  )
  hub_df <- hub_df[order(-hub_df$degree), ]
  write.csv(hub_df, "results/tables/ppi_degree.csv", row.names = FALSE)
  
  cat("\n=== Highest degree (top 10) ===\n")
  print(head(hub_df, 10))
  
  # Yuksek degreeli genes vurgula
  cat("\nHub genler (degree > 5):\n")
  print(hub_df$gene[hub_df$degree > 5])
}

cat("\nSaved:\n")
cat("  -> results/tables/ppi_interactions.csv\n")
cat("  -> results/tables/ppi_degree.csv\n")
cat("  -> results/figures/ppi_network.png\n")
