# Validation with OmicVerse 2.4.3

The latest ordered run used Python 3.11.18, OmicVerse 2.4.3 and the separately configured R environments in the [README](README.md). A de-identified [machine-readable summary](validation/omicverse_2.4.3_run.json) records the executed source commit, normalized code-cell hashes and aggregate checks. Notebooks 00–07 all completed in order. In notebook 06, blood ambient, lung ambient and lung fine-age ran consecutively in the same notebook execution; each stage had to succeed before the next began. The two archived upstream notebooks that regenerate labels were outside this run.

The run used accepted frozen cell and cell-state annotations and previously prepared intermediates. In particular, 76 blood and 166 lung DecontX fits were reused, not refitted; their inputs and copied fit objects were checked against the accepted sources. These inputs are not distributed in this repository. See the [input layout](manifests/REQUIRED_INPUT_LAYOUT.tsv), [input hashes](manifests/INPUTS_OBSERVED.tsv) and module READMEs for acquisition and configuration. GEO downloads alone do not supply all required inputs.

## Main findings and checks

The tested outputs agreed with the main reported directions: the adjusted discovery blood broad-monocyte KCNE1 estimate was positive (log2FC 0.758; native FDR 0.0166); in lung, classical monocytes were positive (0.843; genome-wide FDR 0.016) and alveolar macrophages negative (-0.737; FDR 0.000354). The age/sex-adjusted alveolar-macrophage versus classical-monocyte interaction contrast was -1.403 log2 units. After fine-state composition adjustment, neither parent-level within-population estimate retained genome-wide significance. This adjustment was not applied to the cross-population interaction model. The small external PBMC cohorts yielded imprecise positive estimates; independent external replication is not claimed.

| Comparison | Result |
| --- | --- |
| Blood, candidate and external analytical tables versus earlier verified outputs | 22/22 matched |
| Primary lung model tables versus earlier verified outputs | 27/27 matched |
| Blood sensitivity tables versus reference workbook | 4/4 matched; 148/148 technical checks passed |
| Lung ambient precursor tables versus reference workbook | 4/4 matched |
| Lung ambient genome-wide DESeq2 and voom versus earlier verified outputs | 10/10 and 60/60 matched |
| Lung fine-state genome-wide and summary tables versus earlier verified outputs | 50/50 and 25/25 matched; 28/28 technical checks passed |

Numeric comparisons used relative tolerance 1e-5 and absolute tolerance 1e-12; missingness and table structure were checked. For 25 fine-state/combined tables directly compared with the reference workbook, 24 matched fully; the remaining `Fine_stability` table differed only in three `backend` text values, with no numeric or missingness differences detected. Those historical backend descriptions require author review. Some workbook sheets were outside that direct comparison; four blood sheets were checked separately. These checks do not establish equivalence for unexamined outputs.

The three rendered main figures had the same dimensions as their reference images, but approximately 1.680%, 1.236% and 1.225% of RGB pixels differed, respectively; pixel or byte identity is not claimed. Fine-state labels remain provisional and require biological review.

This is a validation from the specified frozen inputs and reused fits, not independent reproduction from raw data through new annotations. Statistical and biological interpretation requires review. Outputs, patient-level information, frozen labels and sensitive intermediates must remain outside the public repository.
EOF'