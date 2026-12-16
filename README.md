# KCNE1–IPF reviewer-analysis code

This repository organizes the manuscript analysis code into modules: original primary workflows, blood and lung reviewer analyses, sensitivity analyses, and current figure renderers. It is not a verified raw-data-to-paper pipeline. It contains no manuscript, image, patient-level table, count matrix, model fit or credential.

Existing primary models and results are retained. Separate scripts add outcome-versus-control comparisons and a covariate-by-cell-type interaction sensitivity. Plot updates change display labels, confidence-interval visibility and FDR symbols, not the plotted estimates. Each analysis writes to a separate output root; historical inputs must remain read-only.

## Ordered analysis notebooks

Start with [the eight numbered notebooks](notebooks/README.md) for the manuscript workflow. They preview actual script calls by default and run them only after explicit configuration. The notebooks link to the original preprocessing notebooks and preserve the underlying analysis scripts. See their input and environment boundaries before execution.

## Manuscript-oriented modules

| Manuscript analysis | Code | Scope |
|---|---|---|
| Source inputs and PBMC preprocessing | [primary_analysis/code/00_data_access](primary_analysis/code/00_data_access), [01_pbmc_preprocessing](primary_analysis/code/01_pbmc_preprocessing), [02_annotation](primary_analysis/code/02_annotation), [02_pbmc_doublets](primary_analysis/code/02_pbmc_doublets) | Public input inventory, upstream notebooks, accepted-label replay and singlet pseudobulk preparation |
| Blood differential expression and immune-cell analyses | [primary_analysis/code/03_pbmc_models](primary_analysis/code/03_pbmc_models), [blood](blood) | Original donor models and review-stage composition, monocyte-purity and partner-gene analyses |
| External blood/PBMC cohorts | [primary_analysis/code/04_external_pbmc](primary_analysis/code/04_external_pbmc), [06_bulk_blood](primary_analysis/code/06_bulk_blood) | External PBMC models and targeted mixed-blood comparisons |
| Genetic prioritization | [primary_analysis/code/05_candidate_screen](primary_analysis/code/05_candidate_screen) | All-PBMC/eQTLGen/FinnGen R5 candidate screen |
| Lung differential expression and interaction | [primary_analysis/code/07_lung_models](primary_analysis/code/07_lung_models), [lung](lung) | Earlier pseudobulk/mixed-model sources and final age/sex-adjusted lung models |
| Sensitivity analyses | [sensitivity/blood_ambient](sensitivity/blood_ambient), [sensitivity/lung_ambient](sensitivity/lung_ambient), [sensitivity/lung_fine_age](sensitivity/lung_fine_age) | Ambient RNA, age overlap and fine-state composition analyses reported in the manuscript and S6 |
| Additional datasets reported in S6 | [archived_context](archived_context) | GSE135893, GSE271789 and R12 sources; limitations and non-replication are retained |
| Figures and tables | [figures](figures), [primary_analysis/code/09_tables](primary_analysis/code/09_tables) | Current Figure 1–3 renderers and earlier table-generation sources |

The original and revision-stage modules are distinguished by their recorded analysis scope. In particular, use the final adjusted interaction source in `lung/interaction.R` for the current lung result; older sources are retained for the original workflow and are not represented as interchangeable. See [primary_analysis/README.md](primary_analysis/README.md). This code-only tree does not distribute the manuscript or research data.

## Required inputs and configuration

Set three environment variables to directories you control:

```bash
export KCNE1_PROJECT_ROOT="$(pwd)/research_project"
export KCNE1_REPRO_ROOT="$KCNE1_PROJECT_ROOT/accepted_reproducibility"
export KCNE1_RUN_DIR="$KCNE1_PROJECT_ROOT/reviewer_analysis_output"
```

`KCNE1_PROJECT_ROOT` contains the original processed discovery h5ad, public lung matrix and explicitly reused historical outcome fits. `KCNE1_REPRO_ROOT` points to the accepted analysis-input tree, preserving its `data/processed/` and `results/` layout. `KCNE1_RUN_DIR` is a **separate writable output directory**, never the formal manuscript directory. Copy the source demographic supplement into `$KCNE1_RUN_DIR/lung/sources/` before starting the lung steps.

The complete known input hashes are in [manifests/INPUTS_OBSERVED.tsv](manifests/INPUTS_OBSERVED.tsv). The `historical_inputs/` prefixes are sanitized aliases for archived inputs: users must arrange the corresponding external files under that documented directory. Source paths in the code maps are labels rather than original machine paths. [manifests/REQUIRED_INPUT_LAYOUT.tsv](manifests/REQUIRED_INPUT_LAYOUT.tsv) describes the runtime roots used by the staged scripts. The latter manifest supplements the originally captured hashes; it does not assert that the input data are distributed in this code directory.

Primary data: [GSE233844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233844), [GSE136831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831). Lung age/sex linkage uses the published Adams study Table S1, available in [the PMC7439502 supplementary archive](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7439502/supplementaryFiles). The original supplementary PDF and its text extraction are inputs, not files generated or shipped here. Extract `aba1983_SM.txt` from the exact source PDF with `pdftotext -layout`, and retain the original source archive/PDF for the input hash checks. Public source data must not be confused with the separate accepted processed-data bundle, which is also required.

## Dependencies actually used

See [environment/observed_versions.tsv](environment/observed_versions.tsv), which separates analysis/plotting scope and distribution metadata/runtime versions. Blood computations used the Python 3.10.9 environment; its OmicVerse distribution and runtime version are 2.2.1. A historical Figure 2 runtime record reports Python 3.11.18 / OmicVerse 2.4.3 (see [environment/figure2_runtime_verified.json](environment/figure2_runtime_verified.json)). The current Figure 2 renderer was independently rerun with OmicVerse 1.7.9 on the archived inputs; its PNG was byte-identical to the submitted Figure 2. Marker-mean maximum absolute difference was 4.77e-7 and detection-fraction difference was zero. See [environment/figure2_ov179_validation.json](environment/figure2_ov179_validation.json). This rerun does not establish which environment originally generated the submitted image. NumPy, pandas, SciPy, statsmodels, h5py, anndata, pyarrow, matplotlib and Pillow versions are listed separately for each Python environment. DESeq2 stages used **R 4.4.3 / DESeq2 1.46.0 / data.table 1.18.4**. The negative-binomial mixed models used **R 4.1.3 / lme4 1.1-37 / Matrix 1.6-4**. These are separate R environments; do not silently replace either with the other.

Set `KCNE1_PYTHON`, `KCNE1_DESEQ2_RSCRIPT` and `KCNE1_NB_RSCRIPT` to the corresponding existing analysis executables when they are not on PATH. Set `KCNE1_FIGURE_PYTHON` explicitly to an appropriate plotting interpreter; OmicVerse 1.7.9 reproduced the submitted Figure 2 PNG exactly in the recorded validation. The figure stage does not silently reuse the blood interpreter. Figure 2 calls the actual OmicVerse dotplot API. Fonts use Liberation Sans. Streamed matrix QC additionally needs a C++17 compiler and zlib headers/library; source acquisition/text extraction needs standard unzip and `pdftotext`. No dependency installation is performed by the driver.

## Execution order

From this directory, after configuring the roots and supplying inputs:

```bash
bash run_review_analysis.sh blood
bash run_review_analysis.sh lung-models
bash run_review_analysis.sh lung-qc
bash run_review_analysis.sh paired-check
bash run_review_analysis.sh outcome-vs-control
bash run_review_analysis.sh lung-state-sensitivity
bash run_review_analysis.sh figures
```

- **blood**: raw-count detection/composition summaries → matched primary and composition-adjusted all-PBMC DESeq2 → broad-monocyte leave-one-donor-out analysis → three age/sex/disease-adjusted partial Spearman correlations with donor bootstrap intervals. The 36-month outcome analysis is reused only after checking six source hashes; it is not re-fit by this pipeline.
- **lung-models**: exact published-donor demographic join → within-state disease-only and age/sex-adjusted DESeq2 → full, reduced and complete-pair negative-binomial models. Existing fits in the specified output directory are reused; use a new output directory if you need new fits. Do not mix cached fits from different inputs/settings.
- **lung-qc**: recover one-based KCNE1/mitochondrial gene indices → stream the deposited sparse counts → donor-state detection, composition and depth summaries. Run after demographic preparation. This QC stage does not decontaminate counts; the separate `lung-ambient` module below performs the completed DecontX sensitivity.
- **paired-check**: the recorded alternative-optimizer numerical check for the adjusted complete-pair model. It does fit that already defined model, so run it only as the requested reproduction stage; packaging did not run it.
- **figures**: Figure 1 plus Supplementary Figure S1; Figure 2; Figure 3. Renderers read accepted data and saved model results, save PNG/SVG/TIFF plus figure-source/geometry checks under `$KCNE1_RUN_DIR/rendered/`, and fit no models. They do not generate PDF or edit Word.

Optional archive recovery:

```bash
bash run_review_analysis.sh recover-original-fit
```

This exports the original broad-monocyte DESeq2 result from its archived RDS when a historical compressed table is incomplete. It is not a model refit and is not required to run the new composition/correlation analyses. It requires the historical fit specified in the input-layout manifest.

## Figure and result mapping

| Script(s) | Main outputs / scientific use |
|---|---|
| `blood/prepare.py`, `blood/models.R` | Detection/composition summaries; composition sensitivity; donor-influence results for Supplementary Table S3 |
| `blood/correlations.py` | Three candidate correlations for Supplementary Table S2 |
| `blood/pure_monocytes_prepare.py`, `blood/pure_monocytes_deseq2.R`, `blood/k_channel_partners_summary.py` | Marker-guided 46,310-monocyte purity sensitivity (adjusted, disease-only, 38-donor LOO) and descriptive `KCNQ1`/`KCNH2`/`KCNE1`/`KCNN4`/`KCNK6` donor pseudobulk summaries for Supplementary Table S6 (`Pure_monocytes_K_partners`); `bash run_review_analysis.sh pure-monocytes-k-partners` |
| `lung/prepare.py`, `lung/within_state.R` | Age/sex-adjusted lung effects and matched unadjusted sensitivity; Table 1 / Supplementary Table S5 / Figure 3a |
| `lung/interaction.R`, `lung/check_paired_convergence.R` | Disease-by-state contrasts and recorded numerical check; Supplementary Table S5 |
| `lung/stream_qc.cpp`, `lung/summarize_cell_qc.py` | Donor-state composition and sparse-detection summaries; Supplementary Table S5 |
| `figures/render_figure1.py` | External mixed-blood candidates, DICE reference, discovery broad monocytes; screening source shown in Supplementary Figure S1 |
| `figures/render_figure2.py` | Accepted marker-guided UMAP, expression, marker dotplot and detection strata |
| `figures/render_figure3.py` | Adjusted lung DESeq2 effects and descriptive within-donor contrasts |

This directory deliberately excludes legacy manuscript-generation scripts, prior exploratory branches and code that edits Word/Zotero fields. It also excludes automatic scientific-summary prose builders; current analytical scripts and the necessary figure helpers are retained. Source-to-staged hashes are in [manifests/SOURCE_CODE_MAP.tsv](manifests/SOURCE_CODE_MAP.tsv).

## Secondary analysis details

- **outcome-vs-control**: 24 comparisons across six monocyte compartments and two models. Eight archived broad-class fits are reused only after exact count, donor and design checks; 16 other comparisons are fitted. IPF outcome labels reflect 36-month survival after diagnosis-time sampling. Native DESeq2 adjusted values and BH over all finite P values are separate outputs. The archived fitted objects listed in the input layout are required but are not distributed here.
- **lung-state-sensitivity**: age-by-state and sex-by-state terms are added to the disease-by-state model, with no change to the primary model. Centered age is expressed per 10 years. Primary-fit convergence must pass; nonconvergent alternate fits remain diagnostics only. For the complete-pair sensitivity, the NB dispersion likelihood is optimized over theta 0.1–100000, initialized at 20, using the pinned lme4 optimizer. This avoids the invalid default initializer interval encountered in the original attempt. A nested-model likelihood check guards against a worse solution than the existing shared-covariate fit. No P value is used to select a solution. Failed fits must not be interpreted as sensitivity confirmation.

## Completed blood and lung sensitivities

The current code also includes the completed Supplementary Table S6 analyses. Each module has an actual dependency-ordered driver, explicit input requirements and observed software versions. Their scripts retain the original model formulas, thresholds, label schemes, convergence diagnostics and non-significant results. The repository update packages these effective sources; it does not run new analyses.

| Module / entry point | Published-result correspondence | Required precursor |
|---|---|---|
| [`sensitivity/blood_ambient`](sensitivity/blood_ambient/README.md); `bash run_review_analysis.sh blood-ambient` | Blood DecontX, 42 expression comparisons, six full all-PBMC/eQTLGen/R5 screening pools; S6 `Blood_*` sheets | Accepted singlets/labels/counts and original genetic files; raw-count recovery gates |
| [`sensitivity/lung_ambient`](sensitivity/lung_ambient/README.md); `bash run_review_analysis.sh lung-ambient` | Lung physical-library DecontX, author-subclass composition and joint sensitivities; S6 `P1_*` sheets | Public all-cell matrix, verified demographics and locked reference pseudobulk |
| [`sensitivity/lung_fine_age`](sensitivity/lung_fine_age/README.md); `bash run_review_analysis.sh lung-fine-age` | Age-overlap, KCNE1-blinded fine states, fine-state composition and combined sensitivity; S6 and Figures S3–S6 | Completed lung-ambient outputs plus primary result summaries |

Run the sensitivity stages only when deliberately reproducing them and after following each module's configuration instructions. They use separate output roots and independent DecontX, DESeq2, voom and mixed-model environments. The lung fine-state driver preserves the recorded annotation configuration; it does not substitute new cell labels. No data or fitted objects are provided in the code tree. The stage-specific manifests distinguish available historical input hashes from path/layout requirements.

Static syntax and configuration checks are not an independently executed full reproduction from original GEO inputs. See each module's verification boundary before interpreting the scope of reproducibility.

## Previously examined contextual datasets

[`archived_context/README.md`](archived_context/README.md) contains the actual historical GSE135893 broad-label, GSE271789 full/Mexico City and 989-classical-DEG FinnGen R12 sources corresponding to S6 `Additional_datasets_examined`. They remain separate from the primary all-PBMC R5 workflow. Their input/configuration and historical-environment gaps are documented; no historical model was rerun for this code update. These scripts do not establish external replication or genetic causality.

## Verification and publication boundary

The modular packaging check parsed Python, JSON, notebook code cells and all R sources, and checked shell and C++ syntax. R parsing used R 4.1.3 and did not execute the models. The release was screened for private paths, credentials and unwanted artifact types. These checks do not constitute a full rerun or independent scientific validation. See [REVIEW_PACKAGE_NOTES.md](REVIEW_PACKAGE_NOTES.md) for the current package checks and limits.

Keep scientific input data, generated outputs, manuscripts and images outside this code tree. Required processed inputs and historical fitted objects are described by the manifests and are not supplied. This is not a verified clean-room raw-data-to-manuscript reproduction.


## Repository, license and access

This code is licensed under the MIT License (see `LICENSE`). Repository visibility, editorial access and archiving are distinct actions; no archive DOI is claimed here.

The source tree excludes manuscripts, figure files, supplementary workbooks, count matrices and donor-level records. Required external and processed inputs remain listed in the manifests. This repository does not assert an independent end-to-end reproduction from raw data.

## Privacy-preserving input layout

Some archived input locations and source-provenance labels use the alias `historical_inputs/` in place of internal workspace paths. Before running a stage that needs those files, arrange the externally obtained inputs under the corresponding alias paths in `KCNE1_PROJECT_ROOT`; hashes in the input manifest identify the recorded files. This redaction does not provide the inputs or change statistical model formulas.
