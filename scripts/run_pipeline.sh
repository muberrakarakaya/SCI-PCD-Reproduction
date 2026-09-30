#!/usr/bin/env bash
# ============================================================
# SCI-PCD Reproduction - Full Pipeline
# ============================================================
# Usage:
#   bash scripts/run_pipeline.sh              # Run all steps
#   bash scripts/run_pipeline.sh 04 05 06     # Run specific steps
#   bash scripts/run_pipeline.sh --list       # List available steps
# ============================================================

set -e

cd "$(dirname "$0")/.."

# Colors
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
BLUE='\033[0;34m'
NC='\033[0m'

# Pipeline steps
STEPS=(
  "00_setup:Install R packages"
  "01_download_data:Download GEO datasets"
  "02_process_bulk:Process bulk RNA-seq"
  "03_process_singlecell:Process single-cell"
  "04_deg_analysis:DEG analysis (limma + ComBat)"
  "05_pcd_intersection_gsva:PCD intersection + GSVA"
  "06_enrichment_go_kegg:GO/KEGG enrichment"
  "07_ppi_network:PPI network (STRING)"
  "08_machine_learning:Lasso + Random Forest"
  "09_immune_infiltration:Immune infiltration (ssGSEA)"
  "10_correlation_gsea:Correlation + GSEA"
  "11_regnetwork_tf_mirna:TF/miRNA network"
  "12_immunofluorescence:Expression validation"
  "13_publication_figures:Publication figures"
  "14_improved_figures:Improved figures"
  "15_singlecell_umap:Single-cell UMAP"
)

show_help() {
  echo "🧬 SCI-PCD Reproduction Pipeline"
  echo ""
  echo "Usage:"
  echo "  bash scripts/run_pipeline.sh              Run all steps"
  echo "  bash scripts/run_pipeline.sh 04 05 06     Run specific steps"
  echo "  bash scripts/run_pipeline.sh --list       List available steps"
  echo "  bash scripts/run_pipeline.sh --help       Show this help"
  echo ""
}

list_steps() {
  echo "Available steps:"
  for step in "${STEPS[@]}"; do
    num="${step%%:*}"
    desc="${step##*:}"
    echo "  $num  $desc"
  done
}

# Parse arguments
if [[ "$1" == "--help" || "$1" == "-h" ]]; then
  show_help
  exit 0
fi

if [[ "$1" == "--list" || "$1" == "-l" ]]; then
  list_steps
  exit 0
fi

# Determine which steps to run
if [[ $# -eq 0 ]]; then
  RUN_STEPS=("${STEPS[@]}")
  echo -e "${BLUE}🧬 Running FULL pipeline (16 steps)${NC}"
else
  RUN_STEPS=()
  for arg in "$@"; do
    for step in "${STEPS[@]}"; do
      if [[ "$step" == "$arg"* ]]; then
        RUN_STEPS+=("$step")
      fi
    done
  done
  echo -e "${BLUE}🧬 Running ${#RUN_STEPS[@]} step(s)${NC}"
fi

echo ""

# Create output directories
mkdir -p results/{figures,tables,models,publication}
mkdir -p logs

# Track timing
START_TIME=$(date +%s)
FAILED=0

# Run each step
for step in "${RUN_STEPS[@]}"; do
  num="${step%%:*}"
  desc="${step##*:}"
  script="R/${num}.R"
  log="logs/${num}.log"

  if [[ ! -f "$script" ]]; then
    echo -e "${RED}❌ Script not found: $script${NC}"
    FAILED=$((FAILED + 1))
    continue
  fi

  echo -e "${YELLOW}▶ [$num]${NC} $desc"
  STEP_START=$(date +%s)

  if Rscript "$script" > "$log" 2>&1; then
    STEP_END=$(date +%s)
    DURATION=$((STEP_END - STEP_START))
    echo -e "${GREEN}  ✅ Done in ${DURATION}s${NC}"
  else
    echo -e "${RED}  ❌ Failed — check $log${NC}"
    FAILED=$((FAILED + 1))
  fi
  echo ""
done

# Summary
END_TIME=$(date +%s)
TOTAL=$((END_TIME - START_TIME))
MINUTES=$((TOTAL / 60))
SECONDS=$((TOTAL % 60))

echo "════════════════════════════════════════"
if [[ $FAILED -eq 0 ]]; then
  echo -e "${GREEN}🎉 Pipeline completed successfully!${NC}"
else
  echo -e "${RED}⚠️  Pipeline finished with $FAILED error(s)${NC}"
fi
echo -e "${BLUE}⏱️  Total time: ${MINUTES}m ${SECONDS}s${NC}"
echo "════════════════════════════════════════"
echo ""
echo "📊 Results:"
echo "  Figures:  results/publication/"
echo "  Tables:   results/tables/"
echo "  Models:   results/models/"
echo "  Logs:     logs/"

exit $FAILED
