# Ordered notebooks

These notebooks organize the manuscript workflows as an executable sequence while calling the original scripts rather than reimplementing their models. Set `RUN_ANALYSES = True` in an individual notebook only when its documented inputs, separate output locations and compatible environments are ready. All notebooks are distributed without execution outputs.

1. [00 — Inputs and environment](00_inputs_and_environment.ipynb)
2. [01 — PBMC preprocessing and singlets](01_pbmc_preprocessing.ipynb)
3. [02 — Discovery blood models](02_blood_models.ipynb)
4. [03 — Exploratory candidate prioritization](03_candidate_screen.ipynb)
5. [04 — External PBMC and bulk blood](04_external_and_bulk_blood.ipynb)
6. [05 — Lung models and interaction](05_lung_primary_interaction.ipynb)
7. [06 — Ambient RNA, age and composition sensitivities](06_sensitivity_analyses.ipynb)
8. [07 — Figure rendering and provenance](07_figures_and_provenance.ipynb)

Notebook 01 links to the two original, output-free preprocessing notebooks under `primary_analysis/code/01_pbmc_preprocessing/`. The original models and environment restrictions remain authoritative. Required processed inputs and historical fits are not included; GEO sources alone do not satisfy every stage. Model and figure reruns were not performed for this notebook organization update.
