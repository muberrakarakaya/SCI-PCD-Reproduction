# 🧬 SCI-PCD Reproduction

**Reproduction of:** Wang, Y., Zhang, Z., Gong, W., Lv, Z., Qi, J., Han, S., Liu, B., Song, A., Yang, Z., Duan, L., & Zhang, S. (2025). Analysis and validation of programmed cell death genes associated with spinal cord injury progression based on bioinformatics and machine learning. International immunopharmacology, 149, 114220. https://doi.org/10.1016/j.intimp.2025.114220

[![R](https://img.shields.io/badge/R-%3E%3D%204.3-276DC3?logo=r)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18+-green)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status](https://img.shields.io/badge/status-completed-brightgreen)]()

---

## 📖 Overview

Independent computational reproduction of a study investigating **Programmed Cell Death (PCD)** genes in **Spinal Cord Injury (SCI)**. Integrates bulk RNA-seq + single-cell RNA-seq to identify and validate 5 characteristic genes via bioinformatics and machine learning.

**Overall agreement with original study: 85–90%**

---

## 🚀 Quick Start

    git clone https://github.com/muberrakarakaya/SCI-PCD-Reproduction.git
    cd SCI-PCD-Reproduction

    # Run full pipeline
    bash scripts/run_pipeline.sh

    # Or run specific steps
    bash scripts/run_pipeline.sh 04 05 06

    # List all steps
    bash scripts/run_pipeline.sh --list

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

**All 5 genes significantly elevated in SCI (p < 0.001).**

---

## 📈 Pipeline Overview

| # | Step | Tool |
|---|------|------|
| 00 | Setup | BiocManager |
| 01 | Download | GEOquery |
| 02 | Bulk processing | preprocessCore + sva::ComBat |
| 03 | Single-cell | Seurat + scDblFinder |
| 04 | DEG analysis | limma |
| 05 | PCD intersection | GSVA |
| 06 | GO/KEGG | clusterProfiler |
| 07 | PPI network | STRING |
| 08 | ML selection | glmnet + randomForest |
| 09 | Immune infiltration | GSVA (ssGSEA) |
| 10 | Correlation + GSEA | clusterProfiler |
| 11 | Regulatory network | RegNetwork |
| 12 | Expression validation | Wilcoxon |
| 13 | Publication figures | ggplot2 |
| 14 | Improved figures | ggplot2 |
| 15 | Single-cell UMAP | Seurat |

---

## 🎨 Publication Figures

### Bulk RNA-seq Analysis

**PCA + Volcano Plot**

![PCA + Volcano](results/publication/Fig3_AB.png)

**Top 50 DEG Heatmap**

![Top 50 DEG Heatmap](results/publication/Fig3C_Heatmap_Top50DEG.png)

### PCD Gene Intersection

**Venn Diagram (DEG ∩ PCD)**

![Venn DEG ∩ PCD](results/publication/Fig5_Venn_v2.png)

**PCD Intersection Genes Heatmap**

![PCD Genes Heatmap](results/publication/Fig6A_Heatmap_PCDgenes.png)

**PCD Genes Boxplot**

![PCD Genes Boxplot](results/publication/Fig6B_Boxplot_PCDgenes.png)

### Machine Learning

**ROC Curves**

![ROC Curves](results/publication/Fig8D_ROC_Curves.png)

**Lasso Cross-Validation**

![Lasso CV](results/publication/Fig8A_LassoCV_v2.png)

**Lasso Coefficients**

![Lasso Coefficients](results/publication/Fig8A_LassoCoef.png)

**Random Forest Importance**

![RF Importance](results/publication/Fig8B_RF_Importance_v2.png)

**Lasso ∩ Random Forest Venn**

![Venn ML](results/publication/Fig8C_Venn_v2.png)

### Single-Cell Analysis

**UMAP Clustering**

![UMAP Clusters](results/publication/Fig2B_UMAP_clusters.png)

**Cell Type Marker Expression**

![Marker DotPlot](results/publication/Fig2F_MarkerDotPlot.png)

**5 Characteristic Genes FeaturePlot**

![FeaturePlot 5 Genes](results/publication/Fig2G_FeaturePlot_5genes.png)

**FeaturePlot Split by Group**

![FeaturePlot Split](results/publication/Fig2H_FeaturePlot_split.png)

### Immune Infiltration

**ssGSEA Boxplot**

![Immune Boxplot](results/publication/Fig9A_Immune_Boxplot.png)

**Gene-Immune Correlation**

![Immune Correlation](results/publication/Fig9B_Immune_Correlation.png)

---

## 📊 Datasets

| ID | Type | Platform | Samples |
|----|------|----------|:---:|
| [GSE5296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5296) | Bulk | GPL1261 | 30 (12+18) |
| [GSE47681](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47681) | Bulk | GPL1261 | 12 (4+8) |
| [GSE189070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189070) | Single-cell | GPL24247 | 71,563 cells |

---

## 📂 Repository Structure

    SCI-PCD-Reproduction/
    ├── R/                  # 16 analysis scripts (00-15)
    ├── scripts/
    │   └── run_pipeline.sh # Full pipeline runner
    ├── results/
    │   ├── figures/        # Initial figures
    │   ├── publication/    # Publication-quality figures (300 DPI)
    │   ├── tables/         # Result tables (CSV)
    │   └── models/         # Fitted models (RDS)
    ├── docs/               # Final report
    ├── logs/               # Pipeline logs
    └── data/               # Raw + processed (gitignored)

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

1. **Wang, Y., Zhang, Z., Gong, W., Lv, Z., Qi, J., Han, S., Liu, B., Song, A., Yang, Z., Duan, L., & Zhang, S. (2025). Analysis and validation of programmed cell death genes associated with spinal cord injury progression based on bioinformatics and machine learning. International immunopharmacology, 149, 114220. https://doi.org/10.1016/j.intimp.2025.11420
2. **Hao, Y., Hao, S., Andersen-Nissen, E., Mauck, W.M., 3rd, Zheng, S., Butler, A., Lee, M.J., Wilk, A.J., Darby, C., Zager, M., et al. (2021). Integrated analysis of multimodal single-cell data. Cell, *184*(13), 3573–3587.e29. https://doi.org/10.1016/j.cell.2021.04.048
3. **Ritchie, M.E., Phipson, B., Wu, D., Hu, Y., Law, C.W., Shi, W., & Smyth, G.K. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research, *43*(7), e47. https://doi.org/10.1093/nar/gkv007
4. **Yu, G., Wang, L.G., Han, Y., & He, Q.Y. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS: A Journal of Integrative Biology, *16*(5), 284–287. https://doi.org/10.1089/omi.2011.0118
5. **Szklarczyk, D., Gable, A.L., Lyon, D., Junge, A., Wyder, S., Huerta-Cepas, J., Simonovic, M., Doncheva, N.T., Morris, J.H., Bork, P., Jensen, L.J., & Mering, C.V. (2019). STRING v11: protein–protein association networks with increased coverage, supporting functional discovery in genome-wide experimental datasets. Nucleic Acids Research, *47*(D1), D607–D613. https://doi.org/10.1093/nar/gky1131

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.

---

*Last updated: 2026*
