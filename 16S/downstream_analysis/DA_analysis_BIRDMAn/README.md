# BIRDMAn differential abundance

Execute the 01 model and 02 export notebook in each compartment folder, then the 03 R visualization script. The notebooks specify Diet × Day and four MCMC chains; the export code uses R-hat threshold 1.05 and tail ESS 400. The digesta branch also includes CLR preparation, Spearman correlation and targeted lactate analysis.

## Scripts

| Script | Purpose |
|---|---|
| [`digesta/01_BIRDMAn_digesta.ipynb`](digesta/01_BIRDMAn_digesta.ipynb) | Fit digesta differential-abundance model and inspect posterior diagnostics |
| [`digesta/02_export_BIRDMAn_results_for_R.ipynb`](digesta/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics |
| [`digesta/03_DA_digesta_heatmap_tank.R`](digesta/03_DA_digesta_heatmap_tank.R) | Visualize digesta posterior dietary contrasts |
| [`digesta/04_prepare_digesta_CLR_for_correlation.ipynb`](digesta/04_prepare_digesta_CLR_for_correlation.ipynb) | Prepare CLR microbial features for host-trait correlations |
| [`digesta/05_spearman-corr_digesta_global.R`](digesta/05_spearman-corr_digesta_global.R) | Calculate Spearman associations and display correlation heatmap |
| [`digesta/06_LAB_Dlactate_plot.R`](digesta/06_LAB_Dlactate_plot.R) | Produce targeted lactate-associated microbial figures |
| [`mucus/01_BIRDMAn_mucus.ipynb`](mucus/01_BIRDMAn_mucus.ipynb) | Fit mucus differential-abundance model and inspect posterior diagnostics |
| [`mucus/02_export_BIRDMAn_results_for_R.ipynb`](mucus/02_export_BIRDMAn_results_for_R.ipynb) | Export posterior dietary contrasts and convergence diagnostics |
| [`mucus/03_DA_mucus_heatmap_tank.R`](mucus/03_DA_mucus_heatmap_tank.R) | Visualize mucus posterior dietary contrasts |

