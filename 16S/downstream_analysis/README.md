# Downstream microbiota analyses

Start with `01_16s_import_preprocess.R` or the retained RData objects. Composition, batch assessment, CLR PCA/PERMANOVA, ecological trajectories, tNST, BIRDMAn export and MOFA export are separate downstream branches.

## Scripts

| Script | Purpose |
|---|---|
| [`01_16s_import_preprocess.R`](01_16s_import_preprocess.R) | Import QIIME2 artifacts; curate metadata and compartments, export basic tables, SRS datasets and diversity summaries. |
| [`01_ASVs_collapsed_tables_RA_summary.R`](01_ASVs_collapsed_tables_RA_summary.R) | Calculate descriptive statistics for taxonomic relative-abundance tables (select compartment in script). |
| [`02_RA_alluvional_plot_top_genus.R`](02_RA_alluvional_plot_top_genus.R) | Produce genus-level alluvial composition figure. |
| [`02_microbiota_composition_microViz_ASV.R`](02_microbiota_composition_microViz_ASV.R) | Plot ASV-level composition using microViz. |
| [`03_PLSDAbatch.R`](03_PLSDAbatch.R) | Assess sequencing batch and rearing-tank variation in digesta and mucus. |
| [`04_export_files_for_BIRDMAn_DA_analysis.R`](04_export_files_for_BIRDMAn_DA_analysis.R) | Export count table, taxonomy and phylogenetic inputs for BIRDMAn. |
| [`DA_analysis_BIRDMAn/digesta/01_BIRDMAn_digesta.ipynb`](DA_analysis_BIRDMAn/digesta/01_BIRDMAn_digesta.ipynb) | Fit digesta differential-abundance model and inspect posterior diagnostics. |
| [`DA_analysis_BIRDMAn/digesta/02_export_BIRDMAn_results_for_R.ipynb`](DA_analysis_BIRDMAn/digesta/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics. |
| [`DA_analysis_BIRDMAn/digesta/03_DA_digesta_heatmap_tank.R`](DA_analysis_BIRDMAn/digesta/03_DA_digesta_heatmap_tank.R) | Visualize digesta posterior dietary contrasts. |
| [`DA_analysis_BIRDMAn/digesta/04_prepare_digesta_CLR_for_correlation.ipynb`](DA_analysis_BIRDMAn/digesta/04_prepare_digesta_CLR_for_correlation.ipynb) | Prepare CLR microbial features for host-trait correlations. |
| [`DA_analysis_BIRDMAn/digesta/05_spearman-corr_digesta_global.R`](DA_analysis_BIRDMAn/digesta/05_spearman-corr_digesta_global.R) | Calculate Spearman associations and display correlation heatmap. |
| [`DA_analysis_BIRDMAn/digesta/LAB_Dlactate_corr.R`](DA_analysis_BIRDMAn/digesta/LAB_Dlactate_corr.R) | Examine lactic-acid bacteria associations with plasma D-lactate. |
| [`DA_analysis_BIRDMAn/digesta/LAB_Dlactate_plot.R`](DA_analysis_BIRDMAn/digesta/LAB_Dlactate_plot.R) | Produce targeted lactate-associated microbial figures. |
| [`DA_analysis_BIRDMAn/mucus/01_BIRDMAn_mucus.ipynb`](DA_analysis_BIRDMAn/mucus/01_BIRDMAn_mucus.ipynb) | Fit mucus differential-abundance model and inspect posterior diagnostics. |
| [`DA_analysis_BIRDMAn/mucus/02_export_BIRDMAn_results_for_R.ipynb`](DA_analysis_BIRDMAn/mucus/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics. |
| [`DA_analysis_BIRDMAn/mucus/03_DA_mucus_heatmap_tank.R`](DA_analysis_BIRDMAn/mucus/03_DA_mucus_heatmap_tank.R) | Visualize mucus posterior dietary contrasts. |
| [`bonsai_tree_microbiota/bonsai_data_prep_16s.R`](bonsai_tree_microbiota/bonsai_data_prep_16s.R) | Prepare Bonsai inputs and compartment annotations. |
| [`bonsai_tree_microbiota/bonsai_input/bonsai_pipeline.sh`](bonsai_tree_microbiota/bonsai_input/bonsai_pipeline.sh) | Execute Bonsai workflow using command-line environment. |
| [`digesta_microbiota_PCA_factorial_PERMANOVA_bubble.R`](digesta_microbiota_PCA_factorial_PERMANOVA_bubble.R) | Digesta CLR PCA, factorial and day-specific PERMANOVA, effect-size bubble plots. |
| [`ecotraj_dissimilarities.R`](ecotraj_dissimilarities.R) | Bray–Curtis ecological trajectories and temporal speeds. |
| [`mucus_microbiota_PCA_factorial_PERMANOVA_bubble.R`](mucus_microbiota_PCA_factorial_PERMANOVA_bubble.R) | Mucus CLR PCA, factorial and day-specific PERMANOVA, effect-size bubble plots. |
| [`process_datasets_for_MOFA.R`](process_datasets_for_MOFA.R) | Filter ASVs and export CLR sample-by-feature matrices and taxonomy maps. |
| [`tNST.R`](tNST.R) | Estimate taxonomic normalized stochasticity ratio and bootstrap comparisons. |

Run scripts from their intended working directories; see the parent module documentation for analytical settings and file references.
