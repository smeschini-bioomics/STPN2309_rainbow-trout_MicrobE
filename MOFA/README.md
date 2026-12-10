# Multi-omics factor analysis (MOFA2)

Integrate six molecular views (midgut/liver proteome and hPTMs, digesta/mucus microbiota); use host traits as associated metadata.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `MOFA2`, `corrplot`, `data.table`, `dplyr`, `ggplot2`, `matrixStats`, `patchwork`, `readr`, `reticulate`, `scales`, `stringr`, `tibble`, `tidyr`.

MOFA training additionally requires a Python environment with `mofapy2` accessible via `reticulate`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run 01 then 02 to generate metadata, `views.rds` and `covariates.rds`. Train models independently with `Rscript 03_train_mofa_cluster.R 25 87654` (example matching selected model seed). Adapt the Python virtual-environment path. Collect models in `mofa_models/` for 04, then use 05 for downstream interpretation. Alternatively start from released HDF5 models.

| Script | Purpose |
|---|---|
| [`01_metadata_for_omics_preprocess_dataset.R`](01_metadata_for_omics_preprocess_dataset.R) | Assemble sample metadata |
| [`02_data_preparation_for_mofa.R`](02_data_preparation_for_mofa.R) | Align molecular views, filter features, standardize and export training matrices and covariates |
| [`03_train_mofa_cluster.R`](03_train_mofa_cluster.R) | Train one MOFA2 model for the supplied K and seed |
| [`04_compare_models.R`](04_compare_models.R) | Compare models using ELBO and factor similarity heatmap |
| [`05_MOFA_downstream_analysis.R`](05_MOFA_downstream_analysis.R) | Load selected model; characterize global factors and Factor 3, phenotype associations, loadings and GO BP enrichment |

## Analytical settings

Proteins are filtered at SD ≥0.30; molecular views are feature-wise Z-scored before alignment. Models were trained with K = 25 initial factors using 20 different random seeds. The model with the highest evidence lower bound (ELBO) was retained for downstream analyses. `scale_views=FALSE`, `scale_groups=FALSE`, `weight_views=TRUE`, `spikeslab_factors=FALSE`, `spikeslab_weights=TRUE`, slow convergence, maxiter 5,000. The comparison script reads `mofa_models/`. The interpretation script explicitly loads `mofa_models/K25_rs87654.hdf5`, sorts factors and focuses on Factor 3 (global overview first 10).
