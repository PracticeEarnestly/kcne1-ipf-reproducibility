# Previously reported contextual datasets

This directory contains the executed analytical sources behind the `Additional_datasets_examined` worksheet of Supplementary Table S6. These are separate historical analyses, not new external validation, replacements for the primary analyses, or a rerun of the current all-PBMC candidate screen. No models were executed when packaging these scripts. No counts, donor tables, fitted objects, results, manuscript or reviewer correspondence are distributed.

| Directory | Actual reported analysis | Boundary |
|---|---|---|
| `gse135893` | Author-label donor pseudobulk; DESeq2 and edgeR disease-only models for Monocytes, Macrophages and Proliferating Macrophages | Does not distinguish classical/nonclassical monocytes or alveolar/interstitial macrophages; no age/sex adjustment. This is the original August broad-label analysis, not the October derived-state model. |
| `gse271789_full` | Fixed marker gate; all 38 PBMC donors; disease-only and recruitment-site-adjusted DESeq2/edgeR | Potential discovery-cohort overlap unresolved; Chicago has IPF only. The October age/sex/site-adjusted three-gene script is not substituted. |
| `gse271789_mexico` | Same provisional marker gate in 10 control/5 IPF Mexico City donors; disease-only DESeq2/edgeR | Geographically separated recruitment does not prove person-level non-overlap. |
| `r12_989deg` | Original 989 classical-monocyte DEG/DICE/eQTLGen/FinnGen R12 screen; 488 source-by-gene tests | Distinct from the all-PBMC R5 screen. Participant overlap with R5; no colocalization. The separate 996-gene R12 analysis is not substituted. |

The original model/threshold/independent-filtering rules are retained, including the differences between the full and Mexico City workflows. Public GSM and deposited sample labels inside the scripts are scientific accession mappings. They are not identities supplied by the investigators. [SOURCE_CODE_MAP.tsv](SOURCE_CODE_MAP.tsv) records original and distributed source hashes. Changes are limited to input/output and interpreter configuration, replacement of historical task-management gates with the original scientific configuration, and extraction of the two exact MR helper functions used by the source wrapper.

## Inputs and execution

Use a fresh output directory outside this code tree and outside the input archive. The commands below deliberately execute historical analyses and were **not** run during packaging. Install/use the recorded environments separately; these scripts install no software and download no data.

**GSE135893:** obtain the deposited `GSE135893_matrix.mtx.gz`, `GSE135893_genes.tsv.gz`, `GSE135893_barcodes.tsv.gz` and `GSE135893_IPF_metadata.csv.gz`. Set `KCNE1_GSE135893_DIR` to their directory. From this directory:

```bash
python gse135893/build_gse135893_author_label_pseudobulk.py "$KCNE1_CONTEXT_RUN"
"$KCNE1_CONTEXT_DESEQ2_RSCRIPT" gse135893/run_gse135893_deseq2.R "$KCNE1_CONTEXT_RUN"
"$KCNE1_CONTEXT_EDGER_RSCRIPT" gse135893/run_gse135893_edger.R "$KCNE1_CONTEXT_RUN"
```

The two R commands directly produce the per-method source tables used by S6. The old project-wide summary/QA builder is excluded because it depends on unrelated historical audit inputs.

The archived sessions record DESeq2 1.42.1/R 4.4.2 and edgeR 3.36.0/R 4.1.3 (limma 3.50.3). Do not silently substitute the newer blood DESeq2 environment. Python requires numpy, pandas and scipy.

**GSE271789:** set `KCNE1_GSE271789_DIR`, `KCNE1_CONTEXT_RUN`, `KCNE1_CONTEXT_DESEQ2_RSCRIPT` and `KCNE1_CONTEXT_EDGER_RSCRIPT`. Full-cohort execution needs the deposited PBMC count-matrix triplets, `GSE271789_family.soft.gz` and `GSE271789_demuxlet-outputs.zip`; Mexico City execution needs the 15 triplets identified by the exact public sample list in its script. Run either:

```bash
python gse271789_full/run_gse271789_full.py
# Set a DIFFERENT fresh KCNE1_CONTEXT_RUN before the subset:
python gse271789_mexico/run_gse271789_mexico.py
```

The Python orchestrators call the included R scripts and preserve the original marker gate, per-donor threshold and donor/site mapping. They require anndata, matplotlib, numpy, pandas, scipy and PyYAML. Historical records identify edgeR 3.36.0/R 4.1.3. A complete time-stamped DESeq2/Python session lock was not saved in these two source runs; their historical interpreter path is not evidence of an immutable environment. Exact clean-environment numerical reproduction therefore remains unverified. Generated plots are PNG only.

**FinnGen R12:** use the exact frozen 989-gene table, DICE monocyte VCF, eQTLGen significant cis-eQTL file, FinnGen R12 IPF summary statistics, PLINK executable and matching 1000 Genomes EUR binary reference. The recorded five main input hashes are in `r12_989deg/INPUTS.tsv`; only file basenames are distributed. Create `$KCNE1_CONTEXT_RUN/tables`, `logs` and `environment`, and set `KCNE1_R12_DEG_FILE` and `KCNE1_R12_OUTCOME` to the original scientific inputs:

```bash
python r12_989deg/01_prepare_exposures.py --deg "$KCNE1_R12_DEG_FILE" --dice "$DICE_MONOCYTE_VCF" --eqtlgen "$KCNE1_EQTLGEN" --outdir "$KCNE1_CONTEXT_RUN/tables"
python r12_989deg/02_extract_finngen_outcome.py --rsids "$KCNE1_CONTEXT_RUN/tables/01_requested_rsids.txt" --finngen "$KCNE1_R12_OUTCOME" --out "$KCNE1_CONTEXT_RUN/tables/02_finngen_R12_IPF_matching_outcome.tsv.gz"
"$KCNE1_R12_RSCRIPT" r12_989deg/03_run_twosample_mr.R "$KCNE1_CONTEXT_RUN" r12_989deg/function_uvmr_revised.R "$PLINK_BINARY" "$EUR_BFILE_PREFIX"
```

The extracted helper file contains only the original `safe_heterogeneity` and `safe_pleiotropy` definitions. R 4.4.3, TwoSampleMR 0.7.9 and ieugwasr 1.1.0.9000 were recorded. PLINK was 1.90b7.2. Exact LD-reference files and their hashes are not distributed; matching that reference is required for numerical replay. Optional `04_finalize_qa.py --run-dir ...` ranks results and checks inputs; it additionally expects the archived DICE/eQTLGen/README files under the run's `inputs/` directory. FinnGen single-variant beta/SE/P are present in the extracted outcome table; allele-frequency context in S6 was read from the original FinnGen row and is not a new model or a separate validated software pipeline.

## Verification boundary

This packaging pass verified Python/R syntax, absence of private machine paths/credentials and source-to-S6 numerical provenance from existing result files. It did not refit models, establish independent replication or reproduce these analyses in fresh environments. Complete raw-data-to-manuscript reproduction is not claimed by this context archive.
