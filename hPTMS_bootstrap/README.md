# Individual histone PTM trajectories

Visualize temporal dynamics of individual histone modifications in both tissues.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `dplyr`, `ggplot2`, `purrr`, `readr`, `tibble`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run the individual bootstrap and composite LOESS scripts using batch-corrected tissue PTM objects and shared metadata.

| Script | Purpose |
|---|---|
| [`composite_figure_ptm_bootstrap_loess.R`](composite_figure_ptm_bootstrap_loess.R) | Produce tissue-level composite LOESS plots for individual PTMs. |
| [`single_ptm_bootstrap_loess.R`](single_ptm_bootstrap_loess.R) | Resample individual fish within diet/day groups and plot PTM trajectories. |

## Analytical settings

The single-PTM script uses 1,000 resamples within diet/day groups; the composite script is a separate visualization. These resamples concern individual fish, not repeated measurements.

## Outputs

`hPTMs_bootstrap/PTM_bootstrap_trajectories/{midgut,liver,all_PTMs_LOESS}/`.

## Reproducing the analysis

Run R scripts from the module directory (or the indicated nested directory), and notebooks from their own working directories. Preserve the sample IDs, metadata, analysis parameters and software versions. Use existing results for downstream inspection when the original upstream inputs are unavailable.

## Script file references

The following are literal data-file names found in the executable source (inputs and outputs, not an exhaustive dependency manifest). Dynamically constructed paths are defined in the scripts.

- `composite_figure_ptm_bootstrap_loess.R`: `input_files/H3_H4_midgut_batch_corrected_limma.rds`, `input_files/H3_H4_liver_batch_corrected_limma.rds`, `metadata_for_omics_data.rds`, `bootstrap_results_1000.rds`.
- `single_ptm_bootstrap_loess.R`: `input_files/H3_H4_midgut_batch_corrected_limma.rds`, `input_files/H3_H4_liver_batch_corrected_limma.rds`, `metadata_for_omics_data.rds`, `bootstrap_results_1000.rds`.
