# Discovery-blood ambient-RNA sensitivity

This module reproduces the completed GSE233844 blood sensitivity analysis behind the four `Blood_*` worksheets in Supplementary Table S6. It adds no new cohort, annotation or model family. The accepted raw-count primary results remain separate. No data, fit objects, manuscript, figures, workbooks or donor-level records are distributed here.

## Exact scope and dependencies

The analysis starts from the accepted processed discovery H5AD (integer `layers/counts`), frozen per-GSM doublet calls, donor metadata and the accepted marker-guided label/display table. These processed inputs are not regenerated in this incremental code module. The preprocessing code and accepted processed-input bundle are needed separately; GEO data alone are not sufficient to execute this module unchanged.

- Discovery data accession: [GSE233844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233844).
- Genetic inputs: eQTLGen phase-I significant cis-eQTL file and the historical FinnGen R5 IPF summary file used in the original screen. No R12 or colocalization step is added.
- Frozen raw all-PBMC differential-expression output, broad-monocyte summary and original complete R5 ranked table are required for baseline recovery checks. These are verification inputs, not parameter-selection inputs.
- [manifests/INPUTS.tsv](manifests/INPUTS.tsv) records every external file needed by this module, including SHA-256 and size. File-valued environment variables use `.` as their relative-path marker. Counts, labels and donor files are intentionally excluded from Git.

Set paths to your existing files and pinned environments, for example:

```bash
export KCNE1_REPRO_ROOT="$PWD/accepted_reproducibility"
export KCNE1_BLOOD_H5AD="$PWD/input/GSE233844_annotated.h5ad"
export KCNE1_BLOOD_BASELINE_R5="$PWD/input/05_ranked_primary_MR.tsv"
export KCNE1_EQTLGEN="$PWD/input/eQTLGen_phase1_significant_cis_eQTLs.txt.gz"
export KCNE1_FINNGEN_R5="$PWD/input/finngen_R5_IPF.gz"
export KCNE1_RUN_DIR="$PWD/analysis_outputs"
# KCNE1_BLOOD_AMBIENT_RUN may optionally override the default
# $KCNE1_RUN_DIR/blood_ambient output directory.
export KCNE1_PYTHON="/path/to/python"
export KCNE1_DECONTX_RSCRIPT="/path/to/decontx/Rscript"
export KCNE1_DESEQ2_RSCRIPT="/path/to/deseq2/Rscript"
export KCNE1_VOOM_RSCRIPT="/path/to/voom/Rscript"
# Optional only if the R 4.1.3 packages live outside its default library paths:
# export KCNE1_VOOM_R_LIBS="/path/to/pinned/R-library"
```

The example executable placeholders are intentional configuration inputs. Do not mix the R environments. DecontX uses R 4.4.3/celda 1.22.0; DESeq2 uses R 4.4.3/DESeq2 1.46.0; continuous-count voom uses R 4.1.3/limma 3.50.3/edgeR 3.36.0. `data.table`, Matrix and gzip support are required; the DESeq2 environment also needs the compressed-input dependencies of `fread`. Python used 3.11.18 with anndata 0.10.9 and the packages listed in [environment/observed_versions.tsv](environment/observed_versions.tsv). The exact recorded AnnData I/O API is used. No packages are installed by the driver.

## Run order

From this module directory:

```bash
bash run.sh check-inputs
bash run.sh check-inputs --verify-hashes
# The following command deliberately runs the full scientific workflow:
bash run.sh all
```

Individual stages can be selected after their prerequisites complete:

| Stage | Actual implementation | Output / role |
|---|---|---|
| `prepare` | `scripts/prepare.py` | Fixed singlet matrices, raw seven-compartment pseudobulks; exact raw all-PBMC/broad count reconstruction |
| `raw-models` | `statistics.py raw`, `deseq.R` | Seven original DESeq2 baseline fits |
| `decontaminate` | `dispatch.py`, `decontx.R` | 38 samples × two supplied-label schemes; no empty-droplet input |
| `aggregate` | `aggregate.R` | Continuous donor pseudobulks; 76 convergence checks and unchanged-label checks |
| `corrected-models` | `statistics.py corrected`, `deseq.R`, `voom.R` | 14 corrected DESeq2 fits and 21 raw/corrected voom fits |
| `screen` | `genetic_screen.py`, `candidate_screen/*.py` | Complete disease-DEG/eQTLGen/R5 screen for all six pools; includes newly eligible genes |
| `summarize` | `summarize.py` | Full-precision S6 `Blood_screening`, `Blood_expression`, `Blood_decontX_summary`, `Blood_DecontX_fits` source tables |
| `qa` | `qa.py` | Baseline recovery, gene-set identity, all genome-wide/screen BH checks, convergence and donor/estimate accounting |
| `plots` | `plots.py` | Optional reviewer sensitivity plots, PNG/SVG only; not replacement manuscript figures |

`all` executes the above sequence and stops on failure. Outputs and logs are written outside the repository under the configured run root. Reusing an existing DecontX `COMPLETE.txt` is allowed only with the same verified inputs/configuration; use a fresh run directory if any input changes.

## Preserved scientific decisions

- Fixed 158,717 singlets, 38 donors (13 control/25 IPF), 55,874-cell broad parent and accepted downstream labels. KCNE1 is not used to redefine cells.
- DecontX is run per GSM on all retained PBMC cell types using estimated priors and the original fixed sample seeds. Scheme `broad` retains original broad labels. Scheme `merged` merges only the original classical/nonclassical monocyte labels during contamination estimation.
- Corrected counts remain continuous until donor aggregation; only DESeq2 rounds the donor aggregate once. Voom keeps continuous counts.
- Raw-defined filtering sets remain fixed across corrections. Original DESeq2 independent-filtering/Cook settings are preserved. Native FDR and all-finite-P BH are distinct columns; independent-filtered native FDR is allowed to remain missing.
- Each of six all-PBMC DEG pools is screened fully. Gene symbols are uppercased before the original candidate matching and checked for collisions. This preserves the verified symbol-case correction, rather than restricting screening to the original five candidates.
- The same single-variant genetic inputs are reused; re-ranking does not create independent genetic evidence. Non-significant and borderline results are retained. No state-composition or post-selection-inference correction is claimed.

## Verification boundary

Packaging performed syntax, path/configuration and privacy checks only; it did not rerun scientific models or independently reproduce the analysis in a clean environment. The numerical QA script is executable after a full run. It retains the reconstructible raw all-PBMC/broad/R5 baseline checks and all corrected-result checks. Historical one-off integration checks (formal-document hashes and extra/guided frozen-baseline audit TSVs assembled outside the execution chain) are not misrepresented as regenerated by this module. See [manifests/SOURCE_CODE_MAP.tsv](manifests/SOURCE_CODE_MAP.tsv) for original/staged source hashes.
