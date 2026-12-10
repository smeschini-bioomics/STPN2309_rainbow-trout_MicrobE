# DIA proteomics — midgut

Analyze protein abundance, pathway activity, batch effects and multivariate molecular responses.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `ComplexHeatmap`, `GSVA`, `RColorBrewer`, `circlize`, `data.table`, `dplyr`, `ggExtra`, `ggplot2`, `limma`, `mixOmics`, `msdap`, `patchwork`, `purrr`, `readr`, `stringr`, `sva`, `tibble`, `tidyr`, `tidyverse`, `vegan`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run 01 only when regenerating MS-DAP results from original DIA-NN inputs. Scripts 02–03 summarize MS-DAP outputs; 04 produces a filtered matrix. GSVA scoring precedes pathway differential analysis; 07–08 assess/correct batch before multivariate analysis. Treat GSVA and multivariate workflows as separate branches.

| Script | Purpose |
|---|---|
| [`01_MSDAP_DEA_midgut.R`](01_MSDAP_DEA_midgut.R) | Import DIA-NN data into MS-DAP; run seven diet contrasts with multiple differential abundance methods |
| [`02_DEA_results.R`](02_DEA_results.R) | Summarize differential abundance results graphically |
| [`03_DEA_statistic.R`](03_DEA_statistic.R) | Export differential abundance and sample-count summaries |
| [`04_process_matrix.R`](04_process_matrix.R) | Build sample-by-protein quantitative matrix and filter missing features |
| [`05_gsva_scores.R`](05_gsva_scores.R) | Calculate pathway enrichment scores |
| [`06_GSVA_GO_BP_DEA.R`](06_GSVA_GO_BP_DEA.R) | Test day-specific diet effects on GO BP scores with batch and tank accounting |
| [`06_gsva_all_categories_DEA.R`](06_gsva_all_categories_DEA.R) | Summarize differential pathway activity across annotation categories |
| [`07_batch_effect_exploration.R`](07_batch_effect_exploration.R) | Assess batch and biological effects using PCA and PERMANOVA |
| [`08_batch_correction_limma.R`](08_batch_correction_limma.R) | Generate batch-corrected proteome matrix and before/after diagnostics |
| [`09_PCA_factorial_PERMANOVA.R`](09_PCA_factorial_PERMANOVA.R) | Factorial and day-specific PERMANOVA with PCA visualization |

## Analytical settings

MS-DAP uses seven day-specific diet contrasts; detection/quantification minimum 3 and fraction 0.5, minimum one peptide per protein, contrast-specific filtering, five DEA methods (DEqMS, eBayes, msqrobsum, msqrob, msEmpiRe), q threshold 0.05. Random-variable settings: plate, tank and batch_extraction. GO BP differential GSVA uses `~ diet * day_categ + batch`, `duplicateCorrelation` blocking on tank, robust empirical Bayes with `trend = sqrt(gssizes)` and main FDR 0.05. Supplementary FDR is 0.05 for midgut and 0.0001 for liver.
