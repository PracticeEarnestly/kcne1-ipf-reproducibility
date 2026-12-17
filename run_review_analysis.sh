#!/usr/bin/env bash
# Explicitly run one analysis stage. Packaging did not run this driver.
set -euo pipefail
CODE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ "${1:-}" == "--help" || $# -ne 1 ]]; then
  echo 'Usage: run_review_analysis.sh blood|pure-monocytes-k-partners|outcome-vs-control|lung-models|lung-state-sensitivity|lung-qc|paired-check|recover-original-fit|figures|blood-ambient|lung-ambient|lung-fine-age'
  echo 'Set KCNE1_PROJECT_ROOT, KCNE1_REPRO_ROOT and KCNE1_RUN_DIR first.'
  exit 0
fi
# Sensitivity modules have their own explicit input and environment contracts.
case "$1" in
  blood-ambient) exec bash "$CODE_DIR/sensitivity/blood_ambient/run.sh" all ;;
  lung-ambient) exec bash "$CODE_DIR/sensitivity/lung_ambient/run.sh" ;;
  lung-fine-age) exec bash "$CODE_DIR/sensitivity/lung_fine_age/run.sh" ;;
esac
: "${KCNE1_PROJECT_ROOT:?Set project root}"
: "${KCNE1_REPRO_ROOT:?Set accepted reproducibility input root}"
: "${KCNE1_RUN_DIR:?Set a separate analysis output root}"
PYTHON="${KCNE1_PYTHON:-python3}"
DESEQ_R="${KCNE1_DESEQ2_RSCRIPT:-Rscript}"
NB_R="${KCNE1_NB_RSCRIPT:-Rscript}"
run_nb() {
  if [[ -n "${KCNE1_VOOM_R_LIBS:-}" ]]; then
    env R_LIBS_USER="$KCNE1_VOOM_R_LIBS" "$NB_R" "$@"
  else
    "$NB_R" "$@"
  fi
}
case "$1" in
  blood)
    "$PYTHON" "$CODE_DIR/blood/prepare.py"
    "$DESEQ_R" "$CODE_DIR/blood/models.R" "$KCNE1_RUN_DIR/blood" "$KCNE1_REPRO_ROOT/data/processed"
    "$PYTHON" "$CODE_DIR/blood/correlations.py"
    ;;
  lung-models)
    "$PYTHON" "$CODE_DIR/lung/prepare.py"
    "$DESEQ_R" "$CODE_DIR/lung/within_state.R" "$KCNE1_RUN_DIR/lung" "$KCNE1_REPRO_ROOT"
    run_nb "$CODE_DIR/lung/interaction.R" "$KCNE1_RUN_DIR/lung" "$KCNE1_REPRO_ROOT"
    ;;
  pure-monocytes-k-partners)
    "$PYTHON" "$CODE_DIR/blood/pure_monocytes_prepare.py"
    "$DESEQ_R" "$CODE_DIR/blood/pure_monocytes_deseq2.R" "$KCNE1_RUN_DIR/blood/pure_monocytes" "$KCNE1_REPRO_ROOT"
    "$PYTHON" "$CODE_DIR/blood/k_channel_partners_summary.py"
    ;;
  outcome-vs-control)
    mkdir -p "$KCNE1_RUN_DIR/blood/results" "$KCNE1_RUN_DIR/blood/models" "$KCNE1_RUN_DIR/blood/provenance"
    "$DESEQ_R" "$CODE_DIR/blood/outcome_vs_control.R" "$KCNE1_REPRO_ROOT/data/processed" "${KCNE1_BLOOD_FIT_ROOT:-$KCNE1_PROJECT_ROOT/historical_inputs/blood_pseudobulk/results/broad_classes}" "$KCNE1_RUN_DIR/blood"
    ;;
  lung-state-sensitivity)
    mkdir -p "$KCNE1_RUN_DIR/lung/results" "$KCNE1_RUN_DIR/lung/qa"
    run_nb "$CODE_DIR/lung/interaction_by_state.R" "$KCNE1_RUN_DIR/lung" "$KCNE1_REPRO_ROOT/data/processed/GSE136831_KCNE1_interaction_model_input.tsv" 10 "$KCNE1_RUN_DIR/lung/results/age_sex_adjusted_complete_pair.rds"
    ;;
  lung-qc)
    "$PYTHON" "$CODE_DIR/lung/prepare_gene_indices.py"
    mkdir -p "$KCNE1_RUN_DIR/lung/bin" "$KCNE1_RUN_DIR/lung/results"
    "${CXX:-g++}" -O3 -std=c++17 "$CODE_DIR/lung/stream_qc.cpp" -lz -o "$KCNE1_RUN_DIR/lung/bin/stream_qc"
    read -r KCNE1_GENE_ROW < "$KCNE1_RUN_DIR/lung/inputs/kcne1_gene_row_1based.txt"
    "$KCNE1_RUN_DIR/lung/bin/stream_qc" "$KCNE1_PROJECT_ROOT/data_GEO/GSE136831/GSE136831_RawCounts_Sparse.mtx.gz" "$KCNE1_GENE_ROW" "$KCNE1_RUN_DIR/lung/inputs/mitochondrial_gene_rows_1based.txt" "$KCNE1_RUN_DIR/lung/results/cell_count_QC.tsv"
    "$PYTHON" "$CODE_DIR/lung/summarize_cell_qc.py"
    ;;
  paired-check)
    run_nb "$CODE_DIR/lung/check_paired_convergence.R" "$KCNE1_RUN_DIR/lung"
    ;;
  recover-original-fit)
    "$DESEQ_R" "$CODE_DIR/blood/export_original_RDS.R"
    ;;
  figures)
    : "${KCNE1_FIGURE_PYTHON:?Set the validated Python plotting interpreter}"
    "$KCNE1_FIGURE_PYTHON" "$CODE_DIR/figures/render_figure1.py"
    "$KCNE1_FIGURE_PYTHON" "$CODE_DIR/figures/render_figure2.py"
    "$KCNE1_FIGURE_PYTHON" "$CODE_DIR/figures/render_figure3.py"
    ;;
  *) echo "Unknown stage: $1" >&2; exit 2 ;;
esac
