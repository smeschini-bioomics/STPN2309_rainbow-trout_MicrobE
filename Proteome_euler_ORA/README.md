# Shared and tissue-specific proteome repertoires

Compare detected liver and midgut protein sets and characterize their GO biological processes.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `BiocParallel`, `clusterProfiler`, `doParallel`, `dplyr`, `enrichplot`, `eulerr`, `foreach`, `future`, `ggplot2`, `readr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Both scripts use filtered tissue proteomes; Euler plotting and ORA may be run independently. Obtain the external annotation file before ORA.

| Script | Purpose |
|---|---|
| [`euler_proteome.R`](euler_proteome.R) | Identify shared and tissue-specific detected proteins and plot overlap |
| [`ORA_analysis_shared_unique_set.R`](ORA_analysis_shared_unique_set.R) | Perform GO BP over-representation analysis (ORA) of the three protein sets |
