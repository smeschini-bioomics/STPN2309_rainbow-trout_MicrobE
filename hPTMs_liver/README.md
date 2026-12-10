# Histone PTM and peptidoform analysis — liver

Process curated histone precursors and analyze H3/H4 PTMs and histone peptidoforms.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `Biostrings`, `ComplexHeatmap`, `DHARMa`, `MsCoreUtils`, `QFeatures`, `S4Vectors`, `SummarizedExperiment`, `broom.mixed`, `circlize`, `cowplot`, `data.table`, `dplyr`, `emmeans`, `ggExtra`, `ggplot2`, `ggtree`, `glmmTMB`, `hptmUsage`, `limma`, `mixOmics`, `msqrob2`, `patchwork`, `purrr`, `readr`, `stringr`, `tibble`, `tidyr`, `tidyverse`, `vegan`.

The upstream annotation script additionally uses MAFFT.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

00 is upstream Progenesis/annotation preparation; 01 starts from the curated mapped precursor CSV. From 01 outputs, run the two matrix preparation branches (02). Use 03 for batch exploration, `04_DA_hPTM.R` before `04_DA_circular_heatmap.R`, and 05 before downstream PCA/PERMANOVA (06). Individual PTM models use the uncorrected matrix with a batch covariate; corrected matrices are separate downstream inputs.

| Script | Purpose |
|---|---|
| [`00_hptm-usage_preprocess.R`](00_hptm-usage_preprocess.R) | Import Progenesis CSV output raw data and prepare histone/precursor annotations with hptmUsage |
| [`01_msqrob2PTM_filtering_normalization_fixed.R`](01_msqrob2PTM_filtering_normalization_fixed.R) | Process curated precursors, filter and normalize histone PTM and precursor usage |
| [`02_prepare_matrix.R`](02_prepare_matrix.R) | Build sample-by-PTM matrix from H3/H4 usage table |
| [`02_process_matrix_precursor.R`](02_process_matrix_precursor.R) | Build histone peptidoform matrix |
| [`03_batch_effect_pca_exploration.R`](03_batch_effect_pca_exploration.R) | Assess batch, diet, day and tank variation |
| [`04_DA_hPTM.R`](04_DA_hPTM.R) | Fit feature-wise mixed models and export model selection, diagnostics and dietary contrasts |
| [`04_DA_circular_heatmap.R`](04_DA_circular_heatmap.R) | Visualize selected mixed-model contrasts and histone PTM annotation |
| [`05_batch_correction_limma.R`](05_batch_correction_limma.R) | Correct PTM matrix for technical batch and export diagnostics |
| [`05_batch_correction_limma_precursor.R`](05_batch_correction_limma_precursor.R) | Correct peptidoform matrix for technical batch |
| [`06_PCA_factorial_PERMANOVA.R`](06_PCA_factorial_PERMANOVA.R) | Perform PCA and factorial/day-specific PERMANOVA |

## Analytical settings

Core histone families are retained in precursor processing; H3/H4 usage tables support individual PTM analyses. The peptidoform matrix uses a 30% missingness threshold. Feature-wise Gaussian and Student-t mixed models (with/without diet × day dispersion) use diet × day, technical batch and tank random intercept; model diagnostics and HC–NC contrasts are exported. Batch correction uses limma.
