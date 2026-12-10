# QIIME2 sequence processing

Run the FastQC and MultiQC scripts for raw-read QC. The shell script contains the QIIME2 pipeline and reference-database preparation commands; review it section by section and adapt the cluster paths and environment before running. The archived `qiime2_env.txt` records the software environment. Raw sequencing reads and original reference assets are external.

## Scripts

| Script | Purpose |
|---|---|
| [`python_script_fastaQC_report.py`](python_script_fastaQC_report.py) | Run FastQC on sequencing inputs |
| [`python_script_multiQC_report.py`](python_script_multiQC_report.py) | Aggregate quality-control reports using MultiQC |
| [`qiime2_pipeline.sh`](qiime2_pipeline.sh) | QIIME2 sequence processing, reference database preparation, taxonomy, tree and contamination-related workflow commands |
