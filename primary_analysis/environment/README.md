# Environment records

`observed_python_environment.json` and `requirements-observed.txt` record the actual archival/rendering interpreter and installed direct packages. This is not a complete solver lock or proof of the original preprocessing environment. The October archival record documented OmicVerse 2.3.1 for an earlier Figure 2 rendering workflow; it does not establish the environment of the final submitted figure. See the repository root README for the separate current Figure 2 validation.

- Broad/manual PBMC DESeq2 source requires DESeq2 1.46.0; the manual source explicitly requires R 4.4.3. See `pbmc_manual_R_session.txt`.
- Final lung NB: original R 4.1.3 / lme4 1.1-37 / Matrix 1.6-4; its input checksum and numerical diagnostic guards are preserved.
- Lung voom: original R 4.1.3 / edgeR 3.36.0 / limma 3.50.3. Here edgeR supplies TMM/CPM normalization, not a restored edgeR differential-expression analysis.
- External DESeq2 uses the archived group-only model because it is the accepted original design. This archive does not invent age/sex covariates absent from that source.

No environment was created or changed. Model scripts were parsed but not fitted. Do not install all historical R dependencies into a single existing environment without checking compatibility.
