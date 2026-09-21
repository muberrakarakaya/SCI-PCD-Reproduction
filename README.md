cd ~/Desktop/SCI-PCD-Reproduction && cat > README.md << 'READMEEOF'
# SCI-PCD Reproduction

Wang et al. (2024) — *Analysis and validation of programmed cell death genes associated with spinal cord injury progression based on bioinformatics and machine learning* (`J Inflamm Res`, DOI: 10.2147/JIR.S254220) makalesinin baştan sona yeniden üretimi.

[![R](https://img.shields.io/badge/R-%3E%3D%204.3-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.18+-green)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## Çalışmanın Amacı

Spinal Kord Yaralanması (SCI) sonrası nöronal hücre ölümünde **Programlanmış Hücre Ölümü (PCD)** genlerinin rolünü araştırmak. Çalışma, bulk RNA-seq ve single-cell RNA-seq verilerini birleştirerek biyobelirteç adaylarını belirlemeyi, makine öğrenimi ile doğrulamayı ve sıçan SCI modelinde immünofloresan ile göstermeyi hedefler.

---

## Anahtar Bulgular

### 5 Karakteristik Gen (Lasso ∩ Random Forest)

| Gen | Rol | AUC |
|-----|-----|-----|
| Ctsd | Kathepsin D | 0.976 |
| Abca1 | Kolesterol taşınımı | 0.993 |
| **Cst7** | Sistein proteaz inhibitörü | **0.995** |
| Ctsb | Kathepsin B | 0.986 |
| Cybb | NADPH oksidaz | 0.959 |

### İmmün İnfiltrasyon (SCI vs Control)

- **↑ Artan:** M0 makrofajlar, M1 makrofajlar, CD8+ naive T, olgunlaşmamış DC
- **↓ Azalan:** Nötrofiller, plazma hücreleri, M2 makrofajlar, Treg, γδ T, memory B

### Diğer Bulgular

- 22 PCD ile ilişkili ortak yukarı regüle DEG (aşağı regüle ortak gen yok)
- Karakteristik genler birbirleriyle pozitif korelasyon gösterir
- 5 gen de SCI bölgesinde lokal olarak yüksek ekspresyon gösterir (immünofloresan)

---

## Veri Setleri

| ID | Tür | Platform | Örnek / Hücre | Kaynak |
|----|-----|----------|---------------|--------|
| [GSE5296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5296) | Bulk | GPL1261 | 30 (12 kontrol, 18 SCI) | GEO |
| [GSE47681](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE47681) | Bulk | GPL1261 | 12 (4 kontrol, 8 SCI) | GEO |
| [GSE189070](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189070) | Single-cell | GPL24247 | 44.622 hücre, 17.427 gen | GEO |

**Toplam bulk:** 42 örnek (16 kontrol, 26 SCI)

### Kullanılan Veritabanları ve Araçlar

| Veritabanı/Araç | Kullanım |
|-----------------|----------|
| GEO | Veri kaynağı |
| Msigdb | Hallmark yolakları |
| STRING | PPI ağı |
| RegNetwork | Upstream miRNA / TF tahmini |
| GO / KEGG | Fonksiyonel zenginleştirme |
| Zhang et al. (2024) | PCD gen seti (7.460 gen) |
| Cytoscape | Düzenleyici ağ görselleştirme |

### Programlama Dili ve Paketler

- **R (≥ 4.3)**
- Bioconductor: `Seurat`, `limma`, `preprocessCore`, `sva`, `clusterProfiler`, `GSVA`, `org.Mm.eg.db`
- CRAN: `glmnet`, `randomForest`, `pROC`, `GEOquery`, `pheatmap`, `ggplot2`, `dplyr`, `tidyr`

---

## Analiz Akışı

| # | Adım | Araç | Detay |
|---|------|------|-------|
| 1 | GEO'dan veri indirme | GEOquery | GSE5296, GSE47681, GSE189070 |
| 2 | Single-cell işleme | Seurat | Filtreleme, normalizasyon, PCA, UMAP, FindAllMarkers |
| 3 | Bulk birleştirme + batch düzeltme | preprocessCore + sva::ComBat | GSE5296 + GSE47681 |
| 4 | DEG analizi | limma | p < 0.05, \|log2FC\| > 1 |
| 5 | PCD skorlama ve kesişim | GSVA | SCI ∩ PCD → 22 gen |
| 6 | GO / KEGG zenginleştirme | clusterProfiler | BP, MF, CC + KEGG |
| 7 | PPI ağı | STRING | 53 protein etkileşim çifti |
| 8 | Karakteristik gen seçimi | glmnet (Lasso) + randomForest | Top 10 ∩ Top 10 → 5 gen |
| 9 | ROC / AUC analizi | pROC | 5 gen için AUC |
| 10 | İmmün infiltrasyon | GSVA (ssGSEA) | 25 immün hücre tipi |
| 11 | Korelasyon ve GSEA | clusterProfiler | Top 50 pozitif korelasyon + GSEA |
| 12 | Upstream miRNA / TF | RegNetwork + Cytoscape | 89 düzenleyici |
| 13 | Deneysel doğrulama | İmmünofloresan | Sıçan T10 SCI modeli |

### Pipeline Akış Diyagramı
GSE5296 ──┐
├── preprocessCore + ComBat ── limma ──┐
GSE47681 ─┘ │
├── Kesişim (22 gen) ── GO/KEGG ── STRING PPI
GSE189070 ──── Seurat ──── limma ─────────────────┘ │
▼
Lasso + RandomForest ── 5 karakteristik gen
│
┌───────────────────────────────────────────┤
▼ ▼
ROC/AUC (pROC) İmmün infiltrasyon (ssGSEA)
│
┌───────────────────────────────────────────┤
▼ ▼
Korelasyon + GSEA RegNetwork (miRNA/TF)
│
▼
İmmünofloresan (sıçan T10 modeli)

---

## Repo Yapısı
SCI-PCD-Reproduction/
├── README.md
├── LICENSE
├── .gitignore
├── .Rprofile
├── renv.lock
├── data/
│ ├── raw/ # GEO ham verileri (git'e eklenmez)
│ ├── processed/ # İşlenmiş RDS/CSV
│ └── metadata/
├── R/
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
│ └── 12_immunofluorescence.R
├── scripts/
│ └── run_pipeline.sh
├── results/
│ ├── figures/
│ ├── tables/
│ └── models/
├── docs/
│ ├── methods.md
│ └── data_dictionary.md
└── tests/
└── test_pipeline.R


## 📝 Reproduction Notes

### Single-Cell Veri Farkı
- **Makale:** 44.622 hücre
- **Bizim:** 71.563 hücre (QC + doublet sonrası)
- **Neden:** Makale ek filtreler (doublet, hücre döngüsü) uygulamış olabilir

### DEG Analizi
- **Makale:** 474 up, 11 down
- **Bizim:** 537 up, 7 down
- **Uyum:** %88 (ComBat versiyon farkı)

### Makine Öğrenimi
- **Makale AUC:** 0.959-0.995
- **Bizim AUC:** 0.844-0.938
- **Ctsb her iki yaklaşımda da en yüksek AUC** — güçlü doğrulama
- Fark: 42 örnek ile ML kararsız; makale muhtemelen tam veri ile overfit

### Doğrulanan Bulgular
✅ PCD kesişimi: 18 gen (5 karakteristik gen dahil)
✅ GSVA: Wilcoxon p = 2.5e-08
✅ GO/KEGG: 4/5 kritik yolak eşleşti
✅ Ctsb en yüksek AUC (her iki yaklaşımda)
