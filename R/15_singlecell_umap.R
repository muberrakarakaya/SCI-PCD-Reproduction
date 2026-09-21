# ============================================================
# 15_singlecell_umap.R
# Single-cell: PCA + UMAP + clusterleme + anotasyon
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

set.seed(123)

if (basename(getwd()) != "SCI-PCD-Reproduction") {
  setwd("~/Desktop/SCI-PCD-Reproduction")
}

OUT <- "results/publication"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

mem.maxVSize(32000)

# --- 1. Veriyi load ---
cat("Loading data...\n")
seu <- readRDS("data/processed/seurat_clean.rds")
cat("Cell count:", ncol(seu), "\n")

# --- 2. Normalizasyon + variable genler ---
cat("Normalize ediliyor...\n")
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst",
                             nfeatures = 2000, verbose = FALSE)

# --- 3. Olceklendirme ---
cat("Olceklendirme...\n")
seu <- ScaleData(seu, features = VariableFeatures(seu),
                 vars.to.regress = c("nCount_RNA", "percent.mt"),
                 verbose = FALSE)

# --- 4. PCA ---
cat("PCA...\n")
seu <- RunPCA(seu, features = VariableFeatures(seu),
              npcs = 30, verbose = FALSE)

p_elbow <- ElbowPlot(seu, ndims = 30)
ggsave(file.path(OUT, "Fig2A_ElbowPlot.png"), p_elbow,
       width = 7, height = 5, dpi = 300)

# --- 5. UMAP ---
cat("UMAP...\n")
seu <- RunUMAP(seu, dims = 1:20, verbose = FALSE)

# --- 6. Clustering ---
cat("Clustering...\n")
seu <- FindNeighbors(seu, dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)

cat("Cluster count:", length(levels(seu$seurat_clusters)), "\n")

# --- 7. UMAP figuresi ---
cat("UMAP figuresi...\n")

p_umap_cluster <- DimPlot(seu, reduction = "umap",
                          label = TRUE, repel = TRUE, label.size = 5) +
  theme_bw(base_size = 13) +
  labs(title = "UMAP - Clustering (resolution = 0.5)")
ggsave(file.path(OUT, "Fig2B_UMAP_clusters.png"), p_umap_cluster,
       width = 9, height = 7, dpi = 300)

p_umap_group <- DimPlot(seu, reduction = "umap",
                        group.by = "group",
                        cols = c("Control" = "#4575b4", "SCI" = "#d73027")) +
  theme_bw(base_size = 13) +
  labs(title = "UMAP - Control vs SCI")
ggsave(file.path(OUT, "Fig2C_UMAP_group.png"), p_umap_group,
       width = 9, height = 7, dpi = 300)

p_umap_sample <- DimPlot(seu, reduction = "umap",
                         group.by = "sample") +
  theme_bw(base_size = 12) +
  labs(title = "UMAP - Samples")
ggsave(file.path(OUT, "Fig2D_UMAP_sample.png"), p_umap_sample,
       width = 10, height = 7, dpi = 300)

p_umap_split <- DimPlot(seu, reduction = "umap",
                        split.by = "group", group.by = "group",
                        cols = c("Control" = "#4575b4", "SCI" = "#d73027")) +
  theme_bw(base_size = 13) +
  labs(title = "UMAP - Split by Group")
ggsave(file.path(OUT, "Fig2E_UMAP_split.png"), p_umap_split,
       width = 12, height = 6, dpi = 300)

# --- 8. Marker genes ---
cat("Marker kontrolu...\n")

markers <- c(
  "P2ry12", "Tmem119", "Cx3cr1",
  "Gfap", "Aqp4", "S100b",
  "Snap25", "Syt1", "Rbfox3",
  "Mbp", "Plp1", "Mog",
  "Pdgfra", "Cspg4",
  "Cd68", "Mrc1", "Csf1r",
  "Cd3e", "Cd3d",
  "Cd19", "Ms4a1",
  "Ly6g", "S100a8",
  "Vwf", "Pecam1",
  "Col1a1", "Pdgfrb"
)
markers <- intersect(markers, rownames(seu))
cat("Number of markers found:", length(markers), "\n")

p_dot <- DotPlot(seu, features = markers, cluster.idents = TRUE) +
  RotatedAxis() +
  theme_bw(base_size = 10) +
  labs(title = "Cell Type Marker Expression")
ggsave(file.path(OUT, "Fig2F_MarkerDotPlot.png"), p_dot,
       width = 14, height = 8, dpi = 300)

# --- 9. 5 characteristic gen ---
cat("Characteristic genes...\n")
paper_genes <- c("Ctsd", "Abca1", "Cst7", "Ctsb", "Cybb")
paper_genes <- intersect(paper_genes, rownames(seu))

if (length(paper_genes) > 0) {
  p_features <- FeaturePlot(seu, features = paper_genes,
                             ncol = 5, pt.size = 0.3,
                             cols = c("lightgrey", "red")) &
    theme_bw(base_size = 10)
  ggsave(file.path(OUT, "Fig2G_FeaturePlot_5genes.png"), p_features,
         width = 18, height = 4, dpi = 300)

  p_features_split <- FeaturePlot(seu, features = paper_genes,
                                   split.by = "group",
                                   ncol = 5, pt.size = 0.3,
                                   cols = c("lightgrey", "red")) &
    theme_bw(base_size = 9)
  ggsave(file.path(OUT, "Fig2H_FeaturePlot_split.png"), p_features_split,
         width = 18, height = 8, dpi = 300)
}

# --- 10. Cell ratio ---
cat("Cell ratio...\n")

ratio_df <- seu@meta.data %>%
  group_by(seurat_clusters, group) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n / sum(n))

p_ratio <- ggplot(ratio_df, aes(x = seurat_clusters, y = prop, fill = group)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = c("Control" = "#4575b4", "SCI" = "#d73027")) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(title = "Cell Ratio - Group", x = "Cluster", y = "Ratio")
ggsave(file.path(OUT, "Fig2I_CellRatio_group.png"), p_ratio,
       width = 10, height = 5, dpi = 300)

ratio_sample <- seu@meta.data %>%
  group_by(seurat_clusters, sample) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n / sum(n))

p_ratio_sample <- ggplot(ratio_sample, aes(x = seurat_clusters, y = prop, fill = sample)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Cell Ratio - Sample", x = "Cluster", y = "Ratio")
ggsave(file.path(OUT, "Fig2J_CellRatio_sample.png"), p_ratio_sample,
       width = 12, height = 5, dpi = 300)

# --- 11. Kaydet ---
saveRDS(seu, "data/processed/seurat_umap.rds")

cat("\n=== TAMAMLANDI ===\n")
cat("Cells:", ncol(seu), "| Clusters:", length(levels(seu$seurat_clusters)), "\n")
cat("Figurler:", OUT, "\n")
