#!/usr/bin/env bash
set -euo pipefail
CODE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
: "${KCNE1_LUNG_AMBIENT_RUN:?Set a separate output root}"
: "${KCNE1_LUNG_GEO:?Set the GSE136831 four-file source directory}"
: "${KCNE1_LUNG_DEMOGRAPHICS:?Set the published donor-demographics TSV}"
: "${KCNE1_PRIMARY_LUNG_RESULTS:?Set previously generated primary lung summary directory}"
: "${KCNE1_REPRO_ROOT:?Set prior reproducibility input root}"
: "${KCNE1_SENSITIVITY_PYTHON:?Python 3.11.18 with scientific dependencies}"
: "${KCNE1_DECONTX_RSCRIPT:?R 4.4.3 with celda 1.22.0}"
: "${KCNE1_DESEQ2_RSCRIPT:?R 4.4.3 with DESeq2 1.46.0}"
: "${KCNE1_VOOM_RSCRIPT:?R 4.1.3 with limma 3.50.3 and edgeR 3.36.0}"
mkdir -p "$KCNE1_LUNG_AMBIENT_RUN"/{inputs,results,qa,logs}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { local label=$1; shift; "$@" >"$KCNE1_LUNG_AMBIENT_RUN/logs/$label.log" 2>&1; }
run environment_decontx "$KCNE1_DECONTX_RSCRIPT" --vanilla -e 'stopifnot(getRversion()=="4.4.3",packageVersion("celda")=="1.22.0");sessionInfo()'
run environment_deseq "$KCNE1_DESEQ2_RSCRIPT" --vanilla -e 'stopifnot(getRversion()=="4.4.3",packageVersion("DESeq2")=="1.46.0");sessionInfo()'
run environment_voom "$KCNE1_VOOM_RSCRIPT" --vanilla -e 'if(nzchar(Sys.getenv("KCNE1_VOOM_R_LIBS"))) .libPaths(c(Sys.getenv("KCNE1_VOOM_R_LIBS"),.libPaths()));stopifnot(getRversion()=="4.1.3",packageVersion("limma")=="3.50.3",packageVersion("edgeR")=="3.36.0");sessionInfo()'
run prepare "$KCNE1_SENSITIVITY_PYTHON" "$CODE/prepare_inputs.py"
run decontx_jobs "$KCNE1_SENSITIVITY_PYTHON" "$CODE/dispatch_decontx.py"
run decontx_diagnostics "$KCNE1_DECONTX_RSCRIPT" --vanilla "$CODE/check_decontx_fits.R" "$KCNE1_LUNG_AMBIENT_RUN"
run aggregate_corrected "$KCNE1_DECONTX_RSCRIPT" --vanilla "$CODE/aggregate_corrected.R" "$KCNE1_LUNG_AMBIENT_RUN"
run summarize_decontx "$KCNE1_SENSITIVITY_PYTHON" "$CODE/summarize_decontx.py"
run composition "$KCNE1_SENSITIVITY_PYTHON" "$CODE/composition.py"
run composition_check "$KCNE1_SENSITIVITY_PYTHON" "$CODE/check_composition_numerics.py"
for state in cMonocyte ncMonocyte Macrophage Macrophage_Alveolar; do
  run "deseq_$state" "$KCNE1_DESEQ2_RSCRIPT" --vanilla "$CODE/deseq_subclass.R" "$KCNE1_LUNG_AMBIENT_RUN" "$state"
done
run collect_deseq "$KCNE1_SENSITIVITY_PYTHON" "$CODE/collect_deseq.py"
for cohort in parent_all core_matched paired57; do
  run "voom_$cohort" "$KCNE1_VOOM_RSCRIPT" --vanilla "$CODE/voom_sensitivity.R" "$KCNE1_LUNG_AMBIENT_RUN" "$cohort"
done
run qa_results "$KCNE1_SENSITIVITY_PYTHON" "$CODE/qa_results.py"
run export "$KCNE1_SENSITIVITY_PYTHON" "$CODE/build_review.py"
