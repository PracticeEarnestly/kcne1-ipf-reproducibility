# KCNE1–IPF reproducibility code

Code and output-free Jupyter notebooks for the KCNE1–IPF analyses. Start with [notebooks 00–07](notebooks/README.md) in numerical order. Set `RUN_ANALYSES = True` only after configuring the required external inputs and fresh output roots. No patient-level data, raw matrices, accepted labels or fitted objects are distributed.

## Archived release

The Zenodo archive for the validated `v2.1.0-omicverse-2.4.3` release is available at [10.5281/zenodo.25327613](https://doi.org/10.5281/zenodo.25327613). The [concept DOI](https://doi.org/10.5281/zenodo.25327612) resolves to the latest version of this archive. The archived files correspond to the release tag; subsequent README updates on `main` are not part of that snapshot.

## Environment

The current validation used Python 3.11.18, OmicVerse 2.4.3 and standard Jupyter. Select that Python kernel and set `KCNE1_PYTHON`, `KCNE1_SENSITIVITY_PYTHON` and `KCNE1_FIGURE_PYTHON` to its executable. Statistical models use separate R installations: `KCNE1_DESEQ2_RSCRIPT` = R 4.4.3 / DESeq2 1.46.0; `KCNE1_DECONTX_RSCRIPT` = R 4.4.3 / celda 1.22.0; `KCNE1_VOOM_RSCRIPT` and `KCNE1_NB_RSCRIPT` = R 4.1.3 / edgeR 3.36.0 / limma 3.50.3 / lme4 1.1-37. Optionally set `KCNE1_VOOM_R_LIBS` to the R 4.1 library; the R 4.4 processes do not use it. R statistical models are not OmicVerse operations. Historical analyses did not necessarily use this current environment. Version observations are not a complete lockfile.

## Inputs and execution

Public deposited files and accessions, including GSE233844, GSE136831, GSE249513 and GSE264196, are listed in [the data manifest](primary_analysis/data/RAW_DATA_MANIFEST.tsv). `primary_analysis/code/00_data_access/download.py` lists sources by default; `--fetch` downloads a selected accession. Links and checksums are recorded observations and availability may change.

Keep input and output roots outside the repository. The [input layout](manifests/REQUIRED_INPUT_LAYOUT.tsv), [recorded input hashes](manifests/INPUTS_OBSERVED.tsv), and module READMEs enumerate additional files. These include accepted cell annotations, pseudobulks, demographic mappings and previously fitted objects; GEO downloads alone are insufficient. The accepted intermediate bundle is not included; obtain the approved inputs from the data custodian and verify the recorded hashes before use. Use `KCNE1_PROJECT_ROOT` for project inputs, `KCNE1_REPRO_ROOT` for accepted reproducibility inputs (`data/processed/` and `results/`), and `KCNE1_RUN_DIR` for new results. Set `KCNE1_PROCESSED_DIR` to the accepted `data/processed` directory and `KCNE1_MODEL_OUTPUT_ROOT` to a fresh external model output root. See the notebooks for stage-specific settings.

1. **00** checks the kernel and inventories public inputs; download only deliberately.
2. **01** checks accepted PBMC labels, doublet calls and raw KCNE1 counts with `KCNE1_BLOOD_H5AD` and `KCNE1_PROCESSED_DIR`. It reuses the frozen annotations; it does not infer new labels. Preserve the required frozen pseudobulks for later stages.
3. **02** runs blood models. `KCNE1_BLOOD_OUTCOME_INPUT` optionally points to the accepted outcome results directory; its default is `historical_inputs/blood_outcomes/results/pbmc` under the project root. `KCNE1_BLOOD_FIT_ROOT` optionally points to the accepted broad-class fitted-object directory; the backward-compatible default is `historical_inputs/blood_pseudobulk/results/broad_classes` under the project root.
4. **03** runs the exploratory candidate screen using `KCNE1_PROCESSED_DIR/candidate_screen/R5` and `KCNE1_SCREEN_OUTPUT`.
5. **04** requires `KCNE1_RAW_DATA_ROOT` with the GSE249513 and GSE264196 directories and `KCNE1_EXTERNAL_OUTPUT_ROOT`. It builds tables under `KCNE1_EXTERNAL_OUTPUT_ROOT/tables` and points `KCNE1_EXTERNAL_INPUT_DIR` there for models. Direct model calls default to `primary_analysis/data/processed/external` when the override is unset. Set `KCNE1_BULK_ROOT` to the bulk input directory, including `GSE33566/GSE33566_gene_level_limma_age_sex_adjusted.tsv.gz`, and `KCNE1_BULK_OUTPUT` to an external output file.
6. **05** runs primary lung models and diagnostics. Before running, place the hash-verified `aba1983_SM.txt`, `aba1983_SM.pdf` and `PMC7439502_supplementary.zip` source files in `KCNE1_RUN_DIR/lung/sources/`; see the [input layout](manifests/REQUIRED_INPUT_LAYOUT.tsv) and [recorded hashes](manifests/INPUTS_OBSERVED.tsv).
7. **06** runs blood ambient, lung ambient, then lung fine-age. Set the variables in the [blood ambient](sensitivity/blood_ambient/README.md), [lung ambient](sensitivity/lung_ambient/README.md), and [fine-age](sensitivity/lung_fine_age/README.md) instructions. `KCNE1_FROZEN_FINE_ROOT` must contain `inputs/myeloid_raw.h5ad` and `results/fine/<parent>/` with the accepted cluster files. The fine driver validates exact CSR arrays, cell/gene order, obs/var metadata and all cluster membership hashes before copying labels. Descriptions remain provisional; reuse is not independent biological validation.
8. **07** renders figures from accepted inputs and outputs. The 2.4.3 renderer ran, but PNG pixels differed from the reference; pixel or byte identity is not claimed.

## Scope

In the latest validation, notebooks 00–07 completed sequentially, including all three stages of 06 in one uninterrupted notebook execution, using frozen labels and existing intermediates. Major result directions agreed with the reference findings. The run reused 76 blood and 166 lung DecontX fits; these were not newly fitted. An independent de novo raw-to-paper reproduction has not been established. Three backend-description text values and some figure pixels differed from the reference. See [validation results](VALIDATION.md) for comparisons and their limits. Generated outputs and sensitive intermediates must remain outside Git.
