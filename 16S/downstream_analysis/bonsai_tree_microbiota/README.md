# Bonsai microbiota tree

Prepare input files with `bonsai_data_prep_16s.R`, then review and execute `bonsai_input/bonsai_pipeline.sh` with the required command-line environment. The retained configuration is `bonsai_results/gut_compartments_final/used_run_configs.yaml`; final tree/layout and preprocessing objects are in the same results hierarchy. Large visualization/intermediate files may be omitted.

## Scripts

| Script | Purpose |
|---|---|
| [`bonsai_data_prep_16s.R`](bonsai_data_prep_16s.R) | Prepare Bonsai inputs and compartment annotations. |
| [`bonsai_input/bonsai_pipeline.sh`](bonsai_input/bonsai_pipeline.sh) | Execute Bonsai workflow using command-line environment. |

Run scripts from their intended working directories; see the parent module documentation for analytical settings and file references.
