#!/usr/bin/env bash
# ============================================================
# SCI-PCD Reproduction - Full Pipeline
# ============================================================
set -e

echo "🧬 SCI-PCD Pipeline başlıyor..."
echo ""

STEPS=(
  "00_setup.R"
  "01_download_data.R"
  "02_process_bulk.R"
  "03_process_singlecell.R"
  "04_deg_analysis.R"
  "05_pcd_intersection_gsva.R"
  "06_enrichment_go_kegg.R"
  "07_ppi_network.R"
  "08_machine_learning.R"
  "09_immune_infiltration.R"
  "10_correlation_gsea.R"
  "11_regnetwork_tf_mirna.R"
  "12_immunofluorescence.R"
)

for step in "${STEPS[@]}"; do
  echo "▶ Adım: $step"
  if Rscript "R/$step" 2>&1 | tee "results/log_${step%.R}.txt"; then
    echo "✅ $step tamamlandı"
  else
    echo "❌ $step başarısız"
    exit 1
  fi
  echo ""
done

echo "🎉 Pipeline tamamlandı!"
