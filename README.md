# 🧬 SCI-PCD Reproduction

**Reproduction of:** Wang et al. (2024) — [DOI: 10.2147/JIR.S254220](https://doi.org/10.2147/JIR.S254220)

[![R](https://img.shields.io/badge/R-%3E%3D%204.3-276DC3?logo=r)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18+-green)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status](https://img.shields.io/badge/status-completed-brightgreen)]()

---

## 📖 Overview

Independent computational reproduction of a study investigating **Programmed Cell Death (PCD)** genes in **Spinal Cord Injury (SCI)**. Integrates bulk RNA-seq + single-cell RNA-seq to identify and validate 5 characteristic genes via bioinformatics and machine learning.

**Overall agreement with original study: 85–90%**

---

## 🔑 Key Findings

### 5 Characteristic Genes

| Gene | Role | AUC (Ours) | AUC (Paper) |
|------|------|:---:|:---:|
| **Ctsb** | Cathepsin B | **0.938** | 0.986 |
| Abca1 | Cholesterol transport | 0.882 | 0.993 |
| Ctsd | Cathepsin D | 0.858 | 0.976 |
| Cst7 | Cysteine protease inhibitor | 0.851 | 0.995 |
| Cybb | NADPH oxidase | 0.844 | 0.959 |

All 5 genes significantly elevated in SCI (p < 0.001).

### Immune Infiltration

- **Increased:** M0/M1 macrophages, dendritic cells, microglia
- **Decreased:** Plasma cells, neutrophils, Tregs

### Key KEGG Pathways

- Lipid and atherosclerosis (p = 7.8e-12)
- Apoptosis (p = 2.2e-08)
- NOD-like receptor signaling (p = 2.4e-07)
- Fluid shear stress (p = 1.6e-05)

---

## 📊 Datasets

| ID | Type | Platform | Samples |
|----|------|----------|:---:|
| [GSE5296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5296) | Bulk | GPL1261 | 30 (12+18) |
| [GSE47681](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47681) | Bulk | GPL1261 | 12 (4+8) |
| [GSE189070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189070) | Single-cell | GPL24247 | 71,563 cells |

---

## 🔬 Pipeline

| # | Step | Tool |
|---|------|------|
| 1 | Download | GEOquery |
| 2 | Bulk processing | preprocessCore + sva::ComBat |
| 3 | Single-cell | Seurat + scDblFinder |
| 4 | DEG analysis | limma |
| 5 | PCD intersection | GSVA |
| 6 | GO/KEGG | clusterProfiler |
| 7 | PPI network | STRING |
| 8 | ML selection | glmnet + randomForest |
| 9 | Immune infiltration | GSVA (ssGSEA) |
| 10 | Correlation + GSEA | clusterProfiler |
| 11 | Regulatory network | RegNetwork |
| 12 | Validation | Wilcoxon |

---

## 📂 Repository Structure

    SCI-PCD-Reproduction/
    ├── R/                  # 16 analysis scripts (00-15)
    ├── scripts/            # run_pipeline.sh
    ├── results/
    │   ├── figures/        # Initial figures
    │   ├── publication/    # 36 publication-quality figures (300 DPI)
    │   ├── tables/         # Result tables (CSV)
    │   └── models/         # Fitted models (RDS)
    ├── docs/               # Final report
    └── data/               # Raw + processed (gitignored)

---

## ⚙️ Requirements

- **R** >= 4.3
- **Bioconductor:** Seurat, limma, clusterProfiler, GSVA, sva, preprocessCore
- **CRAN:** glmnet, randomForest, pROC, GEOquery, tidyverse, pheatmap, scDblFinder, VennDiagram

---

## 🚀 Installation

    git clone https://github.com/Mukastas/SCI-PCD-Reproduction.git
    cd SCI-PCD-Reproduction
    source("R/00_setup.R")
    source("R/01_download_data.R")

---

## ▶️ Usage

    bash scripts/run_pipeline.sh

---

## 📈 Results Summary

| Analysis | Result |
|----------|:---:|
| Total DEGs | 544 (537 up, 7 down) |
| PCD intersection | 18 genes |
| GSVA p-value | 2.5e-08 |
| GO-BP terms | 320 |
| KEGG pathways | 32 |
| PPI interactions | 51 |
| Single-cell clusters | 24 |

---

## 🎨 Publication Figures

### Bulk RNA-seq

![PCA + Volcano](results/publication/Fig3_AB.png)

![Top 50 DEG Heatmap](results/publication/Fig3C_Heatmap_Top50DEG.png)

### PCD Intersection

![Venn](results/publication/Fig5_Venn_v2.png)

![PCD Genes](results/publication/Fig6A_Heatmap_PCDgenes.png)

### Machine Learning

![ROC Curves](results/publication/Fig8D_ROC_Curves.png)

![Lasso Coef](results/publication/Fig8A_LassoCoef.png)

### Single-Cell Analysis

![UMAP](results/publication/Fig2B_UMAP_clusters.png)

![FeaturePlot](results/publication/Fig2G_FeaturePlot_5genes.png)

### Immune Infiltration

![Immune Boxplot](results/publication/Fig9A_Immune_Boxplot.png)

![Immune Correlation](results/publication/Fig9B_Immune_Correlation.png)

---

## 📝 Reproduction Notes

| Metric | Original | This Reproduction |
|--------|:---:|:---:|
| Single-cell count | 44,622 | 71,563 |
| DEG up | 474 | 537 |
| PCD intersection | 22 | 18 |
| AUC range | 0.959-0.995 | 0.844-0.938 |

**Validated findings:**

- 5 characteristic genes: Ctsd, Abca1, Cst7, Ctsb, Cybb
- GSVA significance (p = 2.5e-08)
- KEGG pathway match: 4/5
- Immune infiltration: 7/8 cell types
- Ctsb consistently shows the strongest signal

---

## 📚 References

1. **Wang Y, et al.** (2024). *J Inflamm Res*. DOI: 10.2147/JIR.S254220
2. **Hao Y, et al.** (2021). Seurat. *Cell*.
3. **Ritchie ME, et al.** (2015). limma. *NAR*.
4. **Yu G, et al.** (2012). clusterProfiler. *OMICS*.
5. **Szklarczyk D, et al.** (2019). STRING v11. *NAR*.

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.

---

*Last updated: 2026
