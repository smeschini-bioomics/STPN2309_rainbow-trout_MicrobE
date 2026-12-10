# Targeted hepatic mRNA expression

Analyze relative concentrations of gcka, gckb and g6pcb2a.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `DHARMa`, `dplyr`, `emmeans`, `ggbeeswarm`, `ggplot2`, `ggsignif`, `glmmTMB`, `purrr`, `readr`, `rlang`, `stringr`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run `01_mRNA_level_analysis_tank.R` separately for the intended gene, by changing `file_path` (currently `input_files/gckb.tsv`). Summary scripts require existing model/plot outputs.

| Script | Purpose |
|---|---|
| [`01_mRNA_level_analysis_tank.R`](01_mRNA_level_analysis_tank.R) | Analyze one selected gene per execution; model comparison, diagnostics and plots |
| [`02_sample_size.R`](02_sample_size.R) | Extract sample counts from saved plot objects |
| [`03_model_summary.R`](03_model_summary.R) | Collect model summary information |

## Analytical settings

Candidate mixed models use diet × day and a tank random intercept. Gaussian, log-Gaussian, Student-t and Gamma specifications with optional dispersion modelling are compared; consult the script for its gene-specific handling and diagnostics.
