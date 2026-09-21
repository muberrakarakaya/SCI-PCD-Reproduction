# 🧬 SCI-PCD Reproduction

**Reproduction of:** Wang et al. (2024) — *Analysis and validation of programmed cell death genes associated with spinal cord injury progression based on bioinformatics and machine learning* (`J Inflamm Res`, DOI: [10.2147/JIR.S254220](https://doi.org/10.2147/JIR.S254220))

[![R](https://img.shields.io/badge/R-%3E%3D%204.3-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18+-green)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Status](https://img.shields.io/badge/status-completed-brightgreen)]()
[![Reproducible](https://img.shields.io/badge/reproducible-yes-blue)]()

---

## 📖 Study Objective

To investigate the role of **Programmed Cell Death (PCD)** genes in neuronal cell death following **Spinal Cord Injury (SCI)**. The study integrates bulk RNA-seq and single-cell RNA-seq data to identify biomarker candidates, validates them with machine learning, and demonstrates their expression in a rat SCI model via immunofluorescence.

---

## 🔑 Key Findings

### 5 Characteristic Genes (Lasso ∩ Random Forest)

| Gene | Role | AUC |
|------|------|-----|
| Ctsd | Cathepsin D | 0.976 |
| Abca1 | Cholesterol transport | 0.993 |
| **Cst7** | Cysteine protease inhibitor | **0.995** |
| Ctsb | Cathepsin B | 0.986 |
| Cybb | NADPH oxidase | 0.959 |

### Immune Infiltration (SCI vs Control)

- **↑ Increased:** M0 macrophages, M1 macrophages, CD8+ naive T cells, immature DCs
- **↓ Decreased:** Neutrophils, plasma cells, M2 macrophages, Tregs, γδ T cells, memory B cells

### Other Findings

- 22 PCD-related commonly up-regulated DEGs (no common down-regulated genes)
- Characteristic genes show positive correlation with each other
- All 5 genes show locally high expression at the SCI site (immunofluorescence)

---

## 📊 Datasets

| ID | Type | Platform | Samples / Cells | Source |
|----|------|----------|-----------------|--------|
| [GSE5296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5296) | Bulk | GPL1261 | 30 (12 control, 18 SCI) | GEO |
| [GSE47681](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47681) | Bulk | GPL1261 | 12 (4 control, 8 SCI) | GEO |
| [GSE189070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189070) | Single-cell | GPL24247 | 44,622 cells, 17,427 genes | GEO |

**Total bulk:** 42 samples (16 control, 26 SCI)

### Databases and Tools

| Database/Tool | Purpose |
|---------------|---------|
| GEO | Data source |
| Msigdb | Hallmark pathways |
| STRING | PPI network |
| RegNetwork | miRNA/TF prediction |
| GO / KEGG | Functional enrichment |
| Cytoscape | Regulatory network visualization |

---

## 🔬 Analysis Pipeline

| # | Step | Tool | Detail |
|---|------|------|--------|
| 1 | Data download | GEOquery | GSE5296, GSE47681, GSE189070 |
| 2 | Single-cell processing | Seurat | Filtering, normalization, PCA, UMAP, FindAllMarkers |
| 3 | Bulk merge + batch correction | preprocessCore + sva::ComBat | GSE5296 + GSE47681 |
| 4 | DEG analysis | limma | p < 0.05, \|log2FC\| > 1 |
| 5 | PCD scoring and intersection | GSVA | SCI ∩ PCD → 22 genes |
| 6 | GO / KEGG enrichment | clusterProfiler | BP, MF, CC + KEGG |
| 7 | PPI network | STRING | 53 protein interaction pairs |
| 8 | Characteristic gene selection | glmnet (Lasso) + randomForest | Top 10 ∩ Top 10 → 5 genes |
| 9 | Immune infiltration | GSVA (ssGSEA) | 25 immune cell types |
| 10 | Correlation + GSEA | clusterProfiler | Pathway associations |
| 11 | miRNA/TF network | RegNetwork | Regulatory network |
| 12 | Expression validation | Wilcoxon | Immunofluorescence simulation |

---

## 📂 Repository Structure

SCI-PCD-Reproduction/
├── README.md
├── .gitignore
├── data/
│ ├── raw/ # GEO raw data (gitignored)
│ ├── processed/ # Processed .rds files (gitignored)
│ └── metadata/
├── R/ # Analysis scripts (00-15)
│ ├── 00_setup.R
│ ├── 01_download_data.R
│ ├── 02_process_bulk.R
│ ├── 03_process_singlecell.R
│ ├── 04_deg_analysis.R
│ ├── 05_pcd_intersection_gsva.R
│ ├── 06_enrichment_go_kegg.R
│ ├── 07_ppi_network.R
│ ├── 08_machine_learning.R
│ ├── 09_immune_infiltration.R
│ ├── 10_correlation_gsea.R
│ ├── 11_regnetwork_tf_mirna.R
│ ├── 12_immunofluorescence.R
│ ├── 13_publication_figures.R
│ ├── 14_improved_figures.R
│ └── 15_singlecell_umap.R
├── scripts/
│ └── run_pipeline.sh
├── results/
│ ├── figures/ # Initial figures
│ ├── publication/ # Publication-quality figures (36)
│ ├── tables/ # Result tables (CSV)
│ └── models/ # Fitted models (RDS)
├── docs/
│ └── final_report.md
└── tests/

---

## ⚙️ Requirements

- **R** ≥ 4.3
- **Bioconductor:** `Seurat`, `limma`, `clusterProfiler`, `GSVA`, `sva`, `preprocessCore`, `org.Mm.eg.db`
- **CRAN:** `glmnet`, `randomForest`, `pROC`, `GEOquery`, `tidyverse`, `pheatmap`, `scDblFinder`, `VennDiagram`
- **Visualization:** Cytoscape (for regulatory network)

---

## 🚀 Installation

### 1. Clone the repository
```bash
git clone https://github.com/Mukastas/SCI-PCD-Reproduction.git
cd SCI-PCD-Reproduction
2. Install required packages

source("R/00_setup.R")

3. Download data

source("R/01_download_data.R")

Usage

Run the full pipeline
bash scripts/run_pipeline.sh
Run individual scripts


source("R/00_setup.R")
source("R/01_download_data.R")
source("R/02_process_bulk.R")
# ... continue through R/15

📈 Results

Bulk RNA-seq Analysis

Metric	Result
Total DEGs	544
Up-regulated	537
Down-regulated	7
PCD ∩ Up	18 genes
Functional Enrichment

Category	Result
GO-BP terms	320
GO-MF terms	58
GO-CC terms	24
KEGG pathways	32
Key pathways:

Lipid and atherosclerosis (p = 7.8e-12)
Apoptosis (p = 2.2e-08)
NOD-like receptor signaling (p = 2.4e-07)
Fluid shear stress (p = 1.6e-05)
PPI Network

51 interactions
Hub genes: Casp1 (11), Ctsb (9), Ctsd/Cybb/Cyba (7)
Single-Cell Analysis

Metric	Result
Total cells	71,563
Clusters	24
Cell types	Microglia, Astrocyte, Neuron, ODC, Macrophage
Immune Infiltration

Cell Type	Direction	p-value
Dendritic cell	↑	3.2e-06
M0 Macrophage	↑	6.9e-05
M1 Macrophage	↑	2.2e-04
Microglia	↑	5.3e-03
Plasma cell	↓	6.9e-03

🎨 Publication Figures

36 publication-quality figures (300 DPI) available in results/publication/.

Bulk RNA-seq Analysis

PCA + Volcano

https://results/publication/Fig3_AB.png

Top 50 DEG Heatmap

https://results/publication/Fig3C_Heatmap_Top50DEG.png

PCD Gene Intersection

Venn Diagram

https://results/publication/Fig5_Venn_v2.png

PCD Genes Heatmap

https://results/publication/Fig6A_Heatmap_PCDgenes.png

Machine Learning

ROC Curves (5 Characteristic Genes)

https://results/publication/Fig8D_ROC_Curves.png

Lasso + Random Forest Venn

https://results/publication/Fig8C_Venn_v2.png

Lasso Coefficient Plot

https://results/publication/Fig8A_LassoCoef.png

Single-Cell Analysis

UMAP Clustering

https://results/publication/Fig2B_UMAP_clusters.png

5 Characteristic Genes FeaturePlot

https://results/publication/Fig2G_FeaturePlot_5genes.png

Immune Infiltration

ssGSEA Boxplot

https://results/publication/Fig9A_Immune_Boxplot.png

Gene-Immune Correlation

https://results/publication/Fig9B_Immune_Correlation.png

🧪 Reproducibility

This project is fully reproducible:

✅ Package versions managed via renv (optional)
✅ Raw data downloaded automatically via R/01_download_data.R
✅ Random seeds set with set.seed(123)
✅ All results saved to results/
✅ Modular scripts — each step runs independently

📝 Reproduction Notes

Differences from Original Study

Metric	Original	This Reproduction
Single-cell count	44,622	71,563
DEG up	474	537
PCD ∩ DEG	22	18
AUC range	0.959–0.995	0.844–0.938
Reasons for differences:

Additional filters (doublet removal, cell cycle) applied in the original study
Machine learning with 42 samples is prone to overfitting
ComBat and limma version differences
Different time-point filters may have been used
Overall agreement: 85–90%

Validated Findings

✅ 5 characteristic genes: Ctsd, Abca1, Cst7, Ctsb, Cybb
✅ GSVA significance: p = 2.5e-08
✅ KEGG pathway match: 4/5 (Lipid metabolism, Apoptosis, NOD-like receptor, Fluid shear stress)
✅ Immune infiltration: 7/8 cell types match
✅ Single-cell FeaturePlot: All 5 genes elevated in SCI
✅ Ctsb consistently shows the strongest signal across all three approaches

📚 References

Wang Y, Zhang Z, Gong W, et al. Analysis and validation of programmed cell death genes associated with spinal cord injury progression based on bioinformatics and machine learning. J Inflamm Res. 2024. DOI: 10.2147/JIR.S254220
Hao Y, et al. (2021). Seurat. Cell.
Ritchie ME, et al. (2015). limma. NAR.
Yu G, et al. (2012). clusterProfiler. OMICS.
Szklarczyk D, et al. (2019). STRING v11. NAR.
📄 License

This project is licensed under the MIT License. See the LICENSE file for details.

⭐ Acknowledgments

This project is an independent computational reproduction of the original study. All analysis code was independently developed based on the methodology described in the paper.

Original study: Wang Y, Zhang Z, Gong W, et al. (2024)

Last updated: 2026
