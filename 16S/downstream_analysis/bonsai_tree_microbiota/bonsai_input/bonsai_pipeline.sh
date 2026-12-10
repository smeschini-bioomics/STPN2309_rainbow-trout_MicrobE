exec "$SHELL"
cd ~/Bonsai-data-representation
conda activate bonsai
BASE="/mnt/c/Users/smeschini/Documents/DATA_INRAE/THESE/RESULTS/github_extended/rainbow_trout/09_Multi_omics_fixed"

# GUT COMPARTMENTS — DAM + MAM

# CREATE CONFIG
python bonsai/create_config_file.py \
  --new_yaml_path configs/gut_compartments_final.yaml \
  --dataset gut_compartments_final \
  --data_folder "$BASE/bonsai_input/gut_compartments/" \
  --filenames_data features.txt \
  --results_folder "$BASE/bonsai_results/gut_compartments_final/" \
  --input_is_sanity_output False \
  --verbose True \
  --zscore_cutoff -1 \
  --rescale_by_var True \
  --use_knn 10 \
  --nnn_n_randommoves 1000 \
  --nnn_n_randomtrees 10 \
  --UB_ellipsoid_size 1.0 \
  --spr_strategy large_tree \
  --pickup_intermediate False

# PREPROCESS
python bonsai/bonsai_main.py \
  --config_filepath configs/gut_compartments_final.yaml \
  --step preprocess

# TREE RECONSTRUCTION
python bonsai/bonsai_main.py \
  --config_filepath configs/gut_compartments_final.yaml \
  --step core_calc

# BONSAI METADATA
python bonsai/bonsai_main.py \
  --config_filepath configs/gut_compartments_final.yaml \
  --step metadata

# SWITCH TO BONSAI SCOUT
conda deactivate
conda activate bonsai_scout


# SCOUT PREPROCESSING
python bonsai_scout/bonsai_scout_preprocess.py \
  --results_folder "$BASE/bonsai_results/gut_compartments_final/" \
  --annotation_path "$BASE/bonsai_annotations/gut_compartments/" \
  --take_all_genes False \
  --config_filepath ''

python bonsai_scout/run_bonsai_scout_app.py \
  --results_folder "$BASE/bonsai_results/gut_compartments_final/" \
  --settings_filename bonsai_vis_settings.json \
  --port 1239