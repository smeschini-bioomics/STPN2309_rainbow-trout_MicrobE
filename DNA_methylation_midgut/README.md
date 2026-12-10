# Global DNA methylation — midgut

Model relative global cytosine composition (dC, mdC, hmdC).

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `brms`, `broom.mixed`, `dplyr`, `ggnewscale`, `ggplot2`, `loo`, `patchwork`, `posterior`, `readr`, `scales`, `stringr`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run 01 then 02; 03 uses posterior results from 02. The 04 visualization is a separate branch using the prepared data.

| Script | Purpose |
|---|---|
| [`01_preparing_data.R`](01_preparing_data.R) | Join metadata and calculate relative dC, mdC and hmdC composition |
| [`02_dirichlet_regression.R`](02_dirichlet_regression.R) | Fit Bayesian Dirichlet model, inspect diagnostics and calculate posterior dietary contrasts |
| [`03_dirichlet_regression_heatmap_results.R`](03_dirichlet_regression_heatmap_results.R) | Visualize posterior contrast summaries |
| [`04_methylome_loess_plot_stat.R`](04_methylome_loess_plot_stat.R) | Produce temporal LOESS visualization of cytosine components |

## Analytical settings

Dirichlet regression `cbind(dC_rel, mdC_rel, hmdC_rel) ~ diet * day + (1 | rearing_tank)`; four chains, 3,000 iterations per chain including 1,000 warmup, seed 123, adapt_delta 0.9995, max_treedepth 15. Composition must be strictly positive and sum to one. Fasted observations excluded from regression.
