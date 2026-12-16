# Primary manuscript workflows

These archived source files correspond to the original primary analysis stages. The current review-stage code and the final age/sex-adjusted lung models remain in the repository root modules. The source notebooks contain no saved outputs. No models or notebooks were executed for this packaging update.

- `code/00_data_access`: manifest-based public-data retrieval. `data/RAW_DATA_MANIFEST.tsv` records source URLs and previously observed checksums; status dates are historical. Running the downloader without `--fetch` lists entries and performs no download.
- `code/01_pbmc_preprocessing`, `code/02_annotation`, `code/02_pbmc_doublets`: upstream PBMC processing, accepted annotation replay and singlet pseudobulk construction. Manual labels depend on the locked original cells and clusters.
- `code/03_pbmc_models`: all-PBMC, broad-class and broad-monocyte donor DESeq2 models.
- `code/04_external_pbmc`: external PBMC pseudobulk construction and disease-only DESeq2 models.
- `code/05_candidate_screen`: eQTLGen/FinnGen R5 extraction, harmonization and frozen screen replay.
- `code/06_bulk_blood`: targeted blood-cohort comparisons.
- `code/07_lung_models`: earlier lung pseudobulk and model sources; use the root `lung/` revision module for the final adjusted interaction in the manuscript.
- `code/09_tables`: source for earlier demographic and supplementary-table assembly, requiring external table inputs.

The exact deposited count inputs are not shipped; the workflows also need historical processed intermediate inputs, accepted labels and, for some stages, historical fitted objects. Arrange these under `data/processed/` according to the source code, configure the indicated environment variables and use fresh output locations. Some files are not recoverable from GEO alone. See the root `manifests/` and module documentation for input requirements and limitations. The runtime records in `environment/` are historical observations, not complete environment locks.

`python run_models.py all-pbmc` shows a dry-run command. A model runs only with `--execute` and the required input files and R environment. Running a historical model is not a substitute for validating the final revision analysis.
