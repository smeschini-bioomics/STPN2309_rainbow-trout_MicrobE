# Quantitative equivalence and stability (QuEStVar)

Assess equivalence and differential abundance of proteins and histone peptidoforms by tissue and sampling day.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

Python imports referenced in notebooks/scripts: `matplotlib`, `numpy`, `pandas`, `polars`, `questvar`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run the relevant R preparation script first, then execute the notebook inside its input directory. Both notebooks can also start from the released TSV matrices and metadata.

| Script | Purpose |
|---|---|
| [`questvar_data_prep_peptidofomr.R`](questvar_data_prep_peptidofomr.R) | Export tissue-specific histone peptidoform matrices and metadata for QuEStVar |
| [`questvar_data_prep_proteome.R`](questvar_data_prep_proteome.R) | Export tissue-specific proteome matrices and metadata for QuEStVar |
| [`questvar_input_peptidoforms/peptidoforms.ipynb`](questvar_input_peptidoforms/peptidoforms.ipynb) | Perform QuEStVar comparisons by tissue/day and visualize equivalence and temporal patterns |
| [`questvar_input_protome/proteome.ipynb`](questvar_input_protome/proteome.ipynb) | Perform QuEStVar comparisons by tissue/day and visualize equivalence and temporal patterns |

## Analytical settings

Both notebooks use log2 inputs, `eq_thr=0.5`, `df_thr=1.0`, `p_thr=0.05`, `correction="fdr"`, `allow_missing=True`.
