#!/usr/bin/env bash
set -euo pipefail
CODE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
: "${KCNE1_LUNG_FINE_RUN:?Set a separate output root}"
: "${KCNE1_FROZEN_FINE_ROOT:?Set accepted frozen fine input root}"
: "${KCNE1_LUNG_AMBIENT_RUN:?Completed lung_ambient output is required}"
: "${KCNE1_LUNG_DEMOGRAPHICS:?Published donor-demographics TSV}"
: "${KCNE1_PRIMARY_LUNG_RESULTS:?Primary lung summary directory}"
: "${KCNE1_REPRO_ROOT:?Prior reproducibility input root}"
: "${KCNE1_SENSITIVITY_PYTHON:?Python 3.11.18 / OmicVerse 2.4.3}"
: "${KCNE1_DESEQ2_RSCRIPT:?R 4.4.3 / DESeq2 1.46.0}"
: "${KCNE1_NB_RSCRIPT:?R 4.1.3 / lme4 1.1-37 / Matrix 1.6-4}"
: "${KCNE1_VOOM_RSCRIPT:?R 4.1.3 / limma 3.50.3 / edgeR 3.36.0}"
# Reject overlapping input/output roots before creating or preparing anything.
"$KCNE1_SENSITIVITY_PYTHON" -c 'import os,pathlib; a=pathlib.Path(os.environ["KCNE1_LUNG_FINE_RUN"]).resolve(); b=pathlib.Path(os.environ["KCNE1_FROZEN_FINE_ROOT"]).resolve(); assert a != b and not a.is_relative_to(b) and not b.is_relative_to(a), "Frozen and output roots must be separate"; assert not a.exists() or (a.is_dir() and not any(a.iterdir())), "Fine output root must be empty"'
mkdir -p "$KCNE1_LUNG_FINE_RUN"/{inputs,results,qa,logs}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { local label=$1; shift; "$@" >"$KCNE1_LUNG_FINE_RUN/logs/$label.log" 2>&1; }
run environment_python "$KCNE1_SENSITIVITY_PYTHON" -c 'import sys,importlib.metadata as m; assert sys.version_info[:3]==(3,11,18); assert m.version("omicverse")=="2.4.3"; print(sys.version); print("OmicVerse",m.version("omicverse"))'
run environment_deseq "$KCNE1_DESEQ2_RSCRIPT" --vanilla -e 'stopifnot(getRversion()=="4.4.3",packageVersion("DESeq2")=="1.46.0");sessionInfo()'
run environment_voom "$KCNE1_VOOM_RSCRIPT" --vanilla -e 'if(nzchar(Sys.getenv("KCNE1_VOOM_R_LIBS"))) .libPaths(c(Sys.getenv("KCNE1_VOOM_R_LIBS"),.libPaths()));stopifnot(getRversion()=="4.1.3",packageVersion("limma")=="3.50.3",packageVersion("edgeR")=="3.36.0");sessionInfo()'
run prepare_fine "$KCNE1_SENSITIVITY_PYTHON" "$CODE/prepare_fine.py"
run restore_frozen "$KCNE1_SENSITIVITY_PYTHON" "$CODE/restore_frozen.py"
run freeze_labels "$KCNE1_SENSITIVITY_PYTHON" "$CODE/freeze_annotation.py"
run aggregate_fine "$KCNE1_SENSITIVITY_PYTHON" "$CODE/aggregate_fine.py"
run composition "$KCNE1_SENSITIVITY_PYTHON" "$CODE/fine_composition.py"
run composition_check "$KCNE1_SENSITIVITY_PYTHON" "$CODE/check_composition_fit.py"
run aggregate_decontx "$KCNE1_VOOM_RSCRIPT" --vanilla "$CODE/aggregate_decontx.R" "$KCNE1_LUNG_FINE_RUN"
for state in cMonocyte ncMonocyte Macrophage Macrophage_Alveolar; do
  for upper in 78 67; do
    run "age_${upper}_$state" "$KCNE1_DESEQ2_RSCRIPT" --vanilla "$CODE/age_deseq.R" "$KCNE1_LUNG_FINE_RUN" "$state" "$upper"
  done
  run "fine_deseq_$state" "$KCNE1_DESEQ2_RSCRIPT" --vanilla "$CODE/fine_deseq.R" "$KCNE1_LUNG_FINE_RUN" "$state"
  run "composition_deseq_$state" "$KCNE1_DESEQ2_RSCRIPT" --vanilla "$CODE/composition_adjusted_deseq.R" "$KCNE1_LUNG_FINE_RUN" "$state"
  run "fine_voom_$state" "$KCNE1_VOOM_RSCRIPT" --vanilla "$CODE/fine_voom.R" "$KCNE1_LUNG_FINE_RUN" "$state"
done
for upper in 78 67; do
  run "age_interaction_$upper" "$KCNE1_NB_RSCRIPT" --vanilla "$CODE/age_interaction.R" "$KCNE1_LUNG_FINE_RUN" "$upper"
done
run dispersion_check "$KCNE1_NB_RSCRIPT" --vanilla "$CODE/check_age_dispersion.R" "$KCNE1_LUNG_FINE_RUN"
run compile "$KCNE1_SENSITIVITY_PYTHON" "$CODE/compile_review.py"
run comparisons "$KCNE1_SENSITIVITY_PYTHON" "$CODE/plot_comparison.py"
run qa_results "$KCNE1_SENSITIVITY_PYTHON" "$CODE/qa_results.py"
