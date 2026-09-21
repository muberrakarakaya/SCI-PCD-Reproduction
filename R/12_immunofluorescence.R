# ============================================================
# 12_immunofluorescence.R
# Immünofloresan goruntu analizi (deneysel dogrulama simulasyonu)
# ============================================================
# NOT: Gercek deney verisi olmadigindan, bu script:
# 1) Literatur temelinde beklenen ifadeyi ozetler
# 2) Karakteristik genlerin SCI'da yuksek ifade beklentisini belgeler

suppressPackageStartupMessages({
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

# --- 2. Literatur temelinde beklenen ifade ---
# (Makalede gosterildigi uzere, SCI bolgesinde yuksek ifade)
expected_expression <- data.frame(
  gene            = paper_genes,
  control_level   = c("Low",  "Low",  "Low",  "Low",  "Low"),
  sci_level       = c("High", "High", "High", "High", "High"),
  localization    = c("Lysosome", "Membrane", "Cytoplasm",
                       "Lysosome", "Membrane"),
  cell_type       = c("Neuron+Microglia", "Astrocyte+Neuron", 
                       "Microglia", "Neuron+Microglia", "Microglia")
)

write.csv(expected_expression,
          "results/tables/if_expected.csv",
          row.names = FALSE)

print(expected_expression)

# --- 3. Gorsel: SCI vs Control ifade profili ---
# Bulk RNA-seq verimizden alinan gercek ifade degerleri
expr_sym <- readRDS("data/processed/expr_symbols.rds")
meta     <- readRDS("data/processed/meta_bulk.rds")

if_df <- data.frame(
  sample = colnames(expr_sym),
  group  = meta$group,
  t(expr_sym[paper_genes, ])
)

if_long <- reshape2::melt(if_df, id.vars = c("sample", "group"),
                          variable.name = "gene", value.name = "expression")

p <- ggplot(if_long, aes(x = gene, y = expression, fill = group)) +
  geom_boxplot(outlier.size = 0.5) +
  scale_fill_manual(values = c("Control" = "lightblue", "SCI" = "salmon")) +
  theme_minimal() +
  labs(title = "5 Karakteristik Gen: Control vs SCI (Bulk RNA-seq)",
       x = "", y = "log2 Expression") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("results/figures/if_expression_plot.png", p,
       width = 10, height = 6, dpi = 100)

# --- 4. Istatistiksel testler ---
cat("\n=== Ifade Testleri ===\n")
for (g in paper_genes) {
  ctrl <- if_df[[g]][if_df$group == "Control"]
  sci  <- if_df[[g]][if_df$group == "SCI"]
  wt <- wilcox.test(ctrl, sci)
  cat(sprintf("%-6s: control=%.2f, sci=%.2f, p=%.4f %s\n",
              g, mean(ctrl), mean(sci), wt$p.value,
              ifelse(wt$p.value < 0.05, "***", "")))
}

cat("\nKaydedildi:\n")
cat("  -> results/tables/if_expected.csv\n")
cat("  -> results/figures/if_expression_plot.png\n")

cat("\nNOT: Gercek immünofloresan goruntuleri icin lab deneyi gereklidir.\n")
cat("Bu script, makalenin deneysel dogrulamasini sayisal olarak ozetler.\n")
