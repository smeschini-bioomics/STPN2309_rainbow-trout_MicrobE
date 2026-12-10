# STPN2309 — Rainbow trout MicrobE

Temporal repeated cross-sectional multi-omics analysis in rainbow trout (*Oncorhynchus mykiss*).
This repository contains the analysis workflows used to investigate host physiological, intestinal microbial, proteomic and epigenetic responses to high carbohydrate-to-protein ratio diet.

## Experimental design

Rainbow trout received either a low carbohydrate-to-protein ratio diet (NC) or a high carbohydrate-to-protein ratio diet (HC) diet, with three rearing tanks per diet. Samples were collected on days 1, 2, 3, 4, 10, 15 and 22 after the start of feeding. The molecular analyses include midgut and liver proteomes (bottom-up DIA proteomics), histone post-translational modifications (hPTMs) (bottom-up DDA proteomics), global DNA cytosine modifications (HPLC-UV), and digesta- and mucus-associated intestinal microbiota (16S rRNA gene amplicon sequencing). Host measurements include body weight, plasma glucose, hepatosomatic index and plasma L- and D-lactate, alongside hepatic mRNA measurements (RT-qPCR).

## Repository organization

Each directory contains a dedicated analysis workflow. See its README for script order, inputs and outputs.

| Directory | Analysis |
| --- | --- |
| [`16S/`](16S/README.md) | 16S rRNA amplicon sequencing processing, taxonomic composition, diversity analysis, ecological trajectories, stochasticity, differential abundance and host-trait associations |
| [`Phenotype/`](Phenotype/README.md) | Statistical analysis of body weight, plasma glucose, hepatosomatic index, and plasma L- and D-lactate |
| [`mRNA_liver/`](mRNA_liver/README.md) | Statistical analysis of hepatic mRNA measurements |
| [`DNA_methylation_midgut/`](DNA_methylation_midgut/README.md) | Global cytosine composition analysis using Bayesian Dirichlet regression for compositional data |
| [`DNA_methylation_liver/`](DNA_methylation_liver/README.md) | Global cytosine composition analysis using Bayesian Dirichlet regression for compositional data |
| [`Proteome_midgut/`](Proteome_midgut/README.md) | Differential expression analysis, differential expression at pathway level (GSVA scores), batch assessment and multivariate analysis |
| [`Proteome_liver/`](Proteome_liver/README.md) | Differential expression analysis, differential expression at pathway level (GSVA scores), batch assessment and multivariate analysis |
| [`Proteome_euler_ORA/`](Proteome_euler_ORA/README.md) | Shared and tissue-specific protein sets and functional over-representation analysis (ORA) |
| [`STRING_proteome/`](STRING_proteome/README.md) | Coverage and category summaries of STRING functional annotations against the UniProt trout reference proteome (i.e., 1 gene = 1 protein) used in this study |
| [`hPTMs_midgut/`](hPTMs_midgut/README.md) | Histone precursor annotation, PTM usage quantification, uni- and multi-variate analysis |
| [`hPTMs_liver/`](hPTMs_liver/README.md) | Histone precursor annotation, PTM usage quantification, uni- and multi-variate analysis |
| [`hPTMS_bootstrap/`](hPTMS_bootstrap/README.md) | Bootstrap summaries and visualization of histone PTM abundance trajectories |
| [`hPTMs_global_class_trajectories/`](hPTMs_global_class_trajectories/README.md) | Temporal profiles of acetylation, methylation and lactylation across tissues and diet groups |
| [`QuestVar/`](QuestVar/README.md) | Equivalence and differential testing of proteins and histone peptidoforms between diet groups across sampling days |
| [`MOFA/`](MOFA/README.md) | Unsupervised integration of six molecular views, model training and factor interpretation |
| [`sPLS/`](sPLS/README.md) | Exploratory integration of midgut histone PTMs with digesta-associated microbiota |


## Reproducing the analyses

Clone the repository and navigate into the directory corresponding to the analysis of interest. Most scripts use relative paths and assume that their input files are available in that working directory (or its indicated subdirectories). Run the data preparation scripts before analyses that consume their outputs. Some workflows use precomputed intermediates, external reference files or software environments; consult the local README and the input settings in each script before execution.

```bash
git clone https://github.com/smeschini-bioomics/STPN2309_rainbow-trout_MicrobE.git
cd STPN2309_rainbow-trout_MicrobE
```

R scripts can be run with `Rscript` or interactively in R. Python notebooks should be run from their own directories using a Jupyter kernel with the required packages. Shell scripts require an appropriate Linux/Conda environment. Numbered filenames identify intended stages, but branches with the same prefix can have dependencies on each other; see the module instructions.

### Software

- R: tidyverse, data.table, vegan, glmmTMB, DHARMa, emmeans, brms, limma, GSVA, MS-DAP (`msdap`), QFeatures, msqrob2, hptmUsage, microeco, ecotraj, NST, mixOmics, MOFA2 and supporting visualization packages.
- Python/Jupyter: BIRDMAn, Stan backend, ArviZ, xarray, NumPy, pandas, SciPy, scikit-bio, biom-format, QuestVar, Polars and matplotlib.
- External tools: QIIME 2 (amplicon-2024.10), MAFFT and Bonsai/Scout. MOFA2 cluster training uses a Python environment with `mofapy2` accessed through reticulate.

Package requirements vary by module. Session information is exported by many scripts. The repository should be used with the corresponding recorded software versions where available; the commands above do not install dependencies or constitute a fully pinned environment.

### External reference databases and resources

Some workflows require external reference databases or large input files that are not necessarily distributed with this repository.

| Resource | Version / file | Source |
| --- | --- | --- |
| STRING functional annotations | `110079946.protein.enrichment.terms.v12.0.txt` | [STRING v12.0 – Oncorhynchus mykiss](https://version-12-0.string-db.org/organism/STRG0A55HWH) |
| UniProt reference proteome | UP000193380, downloaded on 2 October 2024 | [UniProt reference proteome](https://www.uniprot.org/proteomes/UP000193380) |
| SILVA reference database | Release 138.2, SSURef NR99 | [SILVA](https://www.arb-silva.de/) |

#### STRING functional annotations

The STRING v12.0 enrichment annotation file is required for functional annotation summaries, GSVA, over-representation analysis and MOFA factor interpretation.

Download: `110079946.protein.enrichment.terms.v12.0.txt`

Place the file in the corresponding working directories:

- `STRING_proteome/`
- `Proteome_midgut/`
- `Proteome_liver/`
- `Proteome_euler_ORA/`
- `MOFA/`

#### UniProt reference proteome

The rainbow trout UniProt reference proteome (UP000193380;NCBI taxonomy ID: 8022; genome assembly GCA-90005705.1) was downloaded on 2 October 2024 and contained 46,436 protein sequences.

The STRING annotation coverage analysis uses: `24_10_02_uniprot-ref_proteome_trout_UP000193380.fasta`

The exact FASTA database used for DIA-NN identification should be retrieved from the associated PRIDE datasets. A newly downloaded UniProt reference proteome may differ from the original version.

#### SILVA reference database

Taxonomic classification of 16S rRNA gene amplicon sequences uses SILVA release 138.2 (SSURef NR99).

Reference sequence retrieval, filtering, V3–V4 region extraction and taxonomic classifier training are documented in `16S/qiime2/qiime2_pipeline.sh`.

### Data and intermediate files

Raw sequencing data, raw mass spectrometry data and original proteomic identification and quantification outputs are deposited in the corresponding public data repositories.

| Dataset | Repository | Accession |
| --- | --- | --- |
| 16S rRNA gene amplicon sequencing | The European Nucleotide Archive (ENA) | PRJEB126088 |
| Midgut proteome | The PRoteomics IDEntifications database (PRIDE) | Pending |
| Liver proteome | The PRoteomics IDEntifications database (PRIDE) | Pending |
| Midgut histone PTMs | The PRoteomics IDEntifications database (PRIDE) | Pending |
| Liver histone PTMs | The PRoteomics IDEntifications database (PRIDE) | Pending |

Processed datasets, intermediate files and statistical outputs are organized within their respective analysis directories. Consult the local README files for input requirements, file locations and script execution order.

## Citation and contact

Please cite the associated study when using these workflows. Contact: Stefano Meschini (`stefanomeschini.bio@gmail.com`).
