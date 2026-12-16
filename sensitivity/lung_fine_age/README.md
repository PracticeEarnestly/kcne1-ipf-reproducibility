# Lung age support and biological fine-state sensitivity

Final effective sources for the prespecified age-overlap windows, exploratory KCNE1-blinded within-parent states, and joint composition/DecontX sensitivities. The driver follows actual dependencies; no models were rerun during this source release.

Complete `lung_ambient` first, then run `bash sensitivity/lung_fine_age/run.sh`. Supply its variables plus `KCNE1_LUNG_FINE_RUN` (a new empty output directory) and `KCNE1_NB_RSCRIPT` (R 4.1.3, lme4 1.1-37, Matrix 1.6-4). `KCNE1_SENSITIVITY_PYTHON` must use Python 3.11.18 / OmicVerse 2.4.3. DESeq2 and voom use the **separate** stacks documented in the sibling module. Read `required_inputs.tsv` before execution. No downloads, environment creation, or submission-file edits are performed.

## Order and fixed scientific choices

1. `prepare_fine.py`: read the phase-one per-library integer matrices and retain the four original myeloid parents (166,495 cells). No additional cell filtering is introduced.
2. `cluster_fine.py`: exclude KCNE1 **before** normalization, feature selection and clustering; normalize to 10,000, log1p, Seurat HVG 2,000 with donor batch, scale cap 10, 30 PCs, 15 neighbors, Leiden resolutions 0.4 and 0.6, seed 20261211. No donor integration or disease regression. The final source retains the actual compatibility fixes: Scanpy HVG with identical Seurat settings, an explicit CSR storage adapter, and exact C++ Leiden for the largest Macrophage parent; Python Leiden for the others. The backend agreement check performed during the original analysis is documented there; this source packaging did not rerun it.
3. `freeze_annotation.py`: attach archived provisional descriptions in `annotation_map.json` to the same cluster memberships before any KCNE1 fine-state inference; donor dominance and coverage are recalculated from clustering output, not bundled participant data. The semantic membership hashes guard against silent relabeling if a different environment yields a different clustering. If these differ, stop and review the marker evidence rather than assigning the archived labels blindly. These labels are exploratory descriptions, not a validated cell ontology.
4. `aggregate_fine.py`, `fine_composition.py`, `check_composition_fit.py`, `aggregate_decontx.R`: exact all-gene partition to parent counts; two Hellinger-composition PCs; beta-binomial proportions; author-label DecontX estimates reused without a second decontamination or rounding.
5. `age_deseq.R` and `age_interaction.R`: both 54–78 and 54–67 year windows. Age is centered and scaled per 10 years. The NB models retain bobyqa/nloptwrap checks and the corrected dispersion search interval 0.1–100,000. Both optimizer diagnostics and intermediate warnings are retained; inferential exports require a passing fit. `check_age_dispersion.R` evaluates the selected dispersion solution; it is part of the computational workflow, not executed in the packaging check.
6. `fine_deseq.R`: raw integer DESeq2 for clusters with at least 10 cells per donor and at least 10 donors per group. Ineligible clusters are explicitly descriptive only. `composition_adjusted_deseq.R` and `fine_voom.R` retain the matched raw/corrected comparison and the two fixed composition covariates. Corrected fractional counts are analyzed with voom, never coerced into DESeq2 integers.
7. `compile_review.py`, `plot_comparison.py`, `qa_results.py`: combine the full-precision tables, generate the scientific plots and verify the output summaries. The plotting paths are output-only; no manuscript or live citation document is opened.

## Table and figure map

| Output | Submission correspondence |
|---|---|
| `export/KCNE1_lung_combined_sensitivity_results.xlsx` | Source tables for Supplementary Table S6; later blood sensitivity and additional-dataset sheets are handled by their own modules, not overwritten by this compiler. |
| `Age_*` tables | S6 age DESeq2, NB contrasts, omnibus and optimizer diagnostics. |
| `Fine_annotation`, `Fine_marker_evidence`, `Fine_coverage`, `Fine_stability`, `Fine_comp_*`, `Fine_DE*` | S6 provisional labels, support, composition and fine-state expression results, including descriptive-only/non-significant results. |
| `Parent_composition_DE`, `Fine_voom_joint`, `Composition_PC_variance` | S6 conditional parent associations and joint sensitivity. |
| `export/figures/Age_sensitivity.{png,svg}` | Figure S3. |
| `export/figures/Fine_state_marker_evidence.{png,svg}` | Figure S4. |
| `export/figures/Fine_state_expression.{png,svg}` | Figure S5. |
| `export/figures/Parent_composition_joint.{png,svg}` | Figure S6. |

Only code, label/marker configuration and non-identifying hashes are bundled. Existing phase-one fits/matrices, donor metadata, primary raw-count interaction inputs and summaries are required externally. This module is not a self-contained download-to-manuscript replay. No convergence, exact reproduction, or whole-pipeline numerical equivalence is claimed from syntax checks alone.
