# Global histone modification class trajectories

Compare acetylation, methylation and lactylation dynamics between diets and tissues.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `dplyr`, `ggplot2`, `patchwork`, `stringr`, `tibble`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run `spahetti_plot.R` with batch-corrected H3/H4 PTM objects and metadata.

| Script | Purpose |
|---|---|
| [`spahetti_plot.R`](spahetti_plot.R) | Calculate individual and composite standardized PTM trajectories and Welch comparisons |

## Analytical settings

Standardize PTM abundances and summarize individual and composite modification-class trajectories; the script includes Welch comparisons.
