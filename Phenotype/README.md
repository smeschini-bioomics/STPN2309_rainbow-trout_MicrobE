# Host physiological traits

Compare body weight, plasma glucose, hepatosomatic index and plasma L-/D-lactate across diets and sampling days.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `DHARMa`, `dplyr`, `emmeans`, `ggbeeswarm`, `ggplot2`, `ggsignif`, `glmmTMB`, `insight`, `ninsight`, `performance`, `purrr`, `readr`, `rlang`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

The five trait scripts are independent; run each from this directory. Run `08_sample_size.R` after the saved plot RDS objects exist.

| Script | Purpose |
|---|---|
| [`01_body_weight_tank_model_pipeline.R`](01_body_weight_tank_model_pipeline.R) | Fit candidate mixed models for body weight, select model, calculate diet contrasts and export figure |
| [`02_plasma_glucose_tank_model_pipeline.R`](02_plasma_glucose_tank_model_pipeline.R) | Fit candidate mixed models for plasma glucose, select model, calculate diet contrasts and export figure |
| [`03_hepatosomatic_index_tank_model_pipeline.R`](03_hepatosomatic_index_tank_model_pipeline.R) | Fit candidate mixed models for hepatosomatic index, select model, calculate diet contrasts and export figure |
| [`04_plasma_llactate_tank_model_pipeline.R`](04_plasma_llactate_tank_model_pipeline.R) | Fit candidate mixed models for plasma llactate, select model, calculate diet contrasts and export figure |
| [`05_plasma_dlactate_tank_model_pipeline.R`](05_plasma_dlactate_tank_model_pipeline.R) | Fit candidate mixed models for plasma dlactate, select model, calculate diet contrasts and export figure |

## Analytical settings

Candidate Gaussian (original and log response), Student-t and Gamma models, each with constant or diet-by-day dispersion, use `response ~ day * diet + (1 | rearing_tank)`. Selection uses convergence/diagnostic adequacy and AIC, with a Jacobian correction for log-response candidates. Day-specific HC–NC contrasts use `emmeans` and BH adjustment.
