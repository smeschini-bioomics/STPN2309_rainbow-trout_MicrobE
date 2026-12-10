# STRING functional annotation coverage

Quantify coverage of STRING functional annotations against the rainbow trout reference proteome.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `dplyr`, `ggplot2`, `patchwork`, `readr`, `scales`, `stringr`, `tidyr`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run `STRING_proteome_annotation_summary.R` after obtaining the exact external FASTA and STRING enrichment file.

| Script | Purpose |
|---|---|
| [`STRING_proteome_annotation_summary.R`](STRING_proteome_annotation_summary.R) | Match reference FASTA identifiers to STRING annotations and quantify coverage and term distributions |

## Analytical settings

Parse reference FASTA protein identifiers, compare them with STRING term annotations and quantify global/category-specific coverage, proteins per term and terms per protein.
