# Intestinal microbiota (V3-V4 16S rRNA amplicon gene sequencing)

Sequence processing and compartment-specific ecological and compositional analyses.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `ComplexHeatmap`, `NST`, `PLSDAbatch`, `RColorBrewer`, `ape`, `biomformat`, `circlize`, `cowplot`, `data.table`, `dplyr`, `ecotraj`, `file2meco`, `forcats`, `ggalluvial`, `ggnewscale`, `ggplot2`, `ggside`, `ggtree`, `gridExtra`, `gridGraphics`, `magrittr`, `mecodev`, `microViz`, `microeco`, `mixOmics`, `patchwork`, `phyloseq`, `purrr`, `readr`, `scales`, `sessioninfo`, `stringr`, `tibble`, `tidyr`, `tidyverse`, `vegan`.

Python imports referenced in notebooks/scripts: `arviz`, `biom`, `birdman`, `matplotlib`, `numpy`, `pandas`, `scipy`, `seaborn`, `skbio`, `xarray`.

Additional command-line tools: QIIME2 (environment specification in `qiime2/qiime2_env.txt`), FastQC, MultiQC and Bonsai.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Start with `qiime2/` only if regenerating upstream artifacts. For downstream work, use the exported microeco objects in `downstream_analysis/RData/`; run preprocessing before composition, batch assessment, multivariate analyses or input exports if rebuilding those objects. BIRDMAn and Bonsai are separate branches; see their nested READMEs.

| Script | Purpose |
|---|---|
| [`qiime2/qiime2_pipeline.sh`](qiime2/qiime2_pipeline.sh) | QIIME2 sequence processing, reference database preparation, taxonomy, tree and contamination-related workflow commands |
| [`qiime2/python_script_fastaQC_report.py`](qiime2/python_script_fastaQC_report.py) | Run FastQC on sequencing inputs |
| [`qiime2/python_script_multiQC_report.py`](qiime2/python_script_multiQC_report.py) | Aggregate quality-control reports using MultiQC |
| [`downstream_analysis/01_16s_import_preprocess.R`](downstream_analysis/01_16s_import_preprocess.R) | Import QIIME2 artifacts; curate metadata and compartments, export basic tables, SRS-rarefied datasets and diversity summaries |
| [`downstream_analysis/01_ASVs_collapsed_tables_RA_summary.R`](downstream_analysis/01_ASVs_collapsed_tables_RA_summary.R) | Calculate descriptive statistics for taxonomic relative-abundance tables (select compartment in script) |
| [`downstream_analysis/02_RA_alluvional_plot_top_genus.R`](downstream_analysis/02_RA_alluvional_plot_top_genus.R) | Produce genus-level alluvial composition figure |
| [`downstream_analysis/02_microbiota_composition_microViz_ASV.R`](downstream_analysis/02_microbiota_composition_microViz_ASV.R) | Plot ASV-level composition using microViz |
| [`downstream_analysis/03_PLSDAbatch.R`](downstream_analysis/03_PLSDAbatch.R) | Assess technical and biological sources of variation in digesta and mucus |
| [`downstream_analysis/04_export_files_for_BIRDMAn_DA_analysis.R`](downstream_analysis/04_export_files_for_BIRDMAn_DA_analysis.R) | Export count table, taxonomy and phylogenetic inputs for BIRDMAn |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/01_BIRDMAn_digesta.ipynb`](downstream_analysis/DA_analysis_BIRDMAn/digesta/01_BIRDMAn_digesta.ipynb) | Fit digesta differential-abundance model and inspect posterior diagnostics |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/02_export_BIRDMAn_results_for_R.ipynb`](downstream_analysis/DA_analysis_BIRDMAn/digesta/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/03_DA_digesta_heatmap_tank.R`](downstream_analysis/DA_analysis_BIRDMAn/digesta/03_DA_digesta_heatmap_tank.R) | Visualize digesta posterior dietary contrasts |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/04_prepare_digesta_CLR_for_correlation.ipynb`](downstream_analysis/DA_analysis_BIRDMAn/digesta/04_prepare_digesta_CLR_for_correlation.ipynb) | Prepare CLR microbial features for host-trait correlations |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/05_spearman-corr_digesta_global.R`](downstream_analysis/DA_analysis_BIRDMAn/digesta/05_spearman-corr_digesta_global.R) | Calculate Spearman associations and display correlation heatmap |
| [`downstream_analysis/DA_analysis_BIRDMAn/digesta/06_LAB_Dlactate_plot.R`](downstream_analysis/DA_analysis_BIRDMAn/digesta/06_LAB_Dlactate_plot.R) | Produce targeted lactate-associated microbial figures |
| [`downstream_analysis/DA_analysis_BIRDMAn/mucus/01_BIRDMAn_mucus.ipynb`](downstream_analysis/DA_analysis_BIRDMAn/mucus/01_BIRDMAn_mucus.ipynb) | Fit mucus differential-abundance model and inspect posterior diagnostics |
| [`downstream_analysis/DA_analysis_BIRDMAn/mucus/02_export_BIRDMAn_results_for_R.ipynb`](downstream_analysis/DA_analysis_BIRDMAn/mucus/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics |
| [`downstream_analysis/DA_analysis_BIRDMAn/mucus/03_DA_mucus_heatmap_tank.R`](downstream_analysis/DA_analysis_BIRDMAn/mucus/03_DA_mucus_heatmap_tank.R) | Visualize mucus posterior dietary contrasts |
| [`downstream_analysis/bonsai_tree_microbiota/bonsai_data_prep_16s.R`](downstream_analysis/bonsai_tree_microbiota/bonsai_data_prep_16s.R) | Prepare Bonsai inputs and compartment annotations |
| [`downstream_analysis/bonsai_tree_microbiota/bonsai_input/bonsai_pipeline.sh`](downstream_analysis/bonsai_tree_microbiota/bonsai_input/bonsai_pipeline.sh) | Execute Bonsai workflow using command-line environment |
| [`downstream_analysis/05_digesta_microbiota_PCA_factorial_PERMANOVA_bubble.R`](downstream_analysis/05_digesta_microbiota_PCA_factorial_PERMANOVA_bubble.R) | Digesta CLR PCA, factorial and day-specific PERMANOVA, effect-size bubble plots |
| [`downstream_analysis/05_mucus_microbiota_PCA_factorial_PERMANOVA_bubble.R`](downstream_analysis/05_mucus_microbiota_PCA_factorial_PERMANOVA_bubble.R) | Mucus CLR PCA, factorial and day-specific PERMANOVA, effect-size bubble plots |
| [`downstream_analysis/06_ecotraj_dissimilarities.R`](downstream_analysis/06_ecotraj_dissimilarities.R) | Bray–Curtis ecological trajectories and temporal speeds |
| [`downstream_analysis/07_tNST.R`](downstream_analysis/07_tNST.R) | Estimate taxonomic normalized stochasticity ratio and bootstrap comparisons |
| [`downstream_analysis/08_composite_microbiota_ecotraj_tNST.R`](downstream_analysis/08_composite_microbiota_ecotraj_tNST.R) | Produce composite figure for ecotraj trajcetories and speed, and tNST analysis |
| [`downstream_analysis/09_process_datasets_for_MOFA.R`](downstream_analysis/09_process_datasets_for_MOFA.R) | Filter ASVs and export CLR sample-by-feature matrices and taxonomy maps |
