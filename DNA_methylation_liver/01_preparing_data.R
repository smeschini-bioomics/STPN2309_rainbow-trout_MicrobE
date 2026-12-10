library(readr)
library(dplyr)

# Load methylome data
methylome <- read_tsv(
  "input_files/methylome.tsv",
  show_col_types = FALSE
)

# Load master metadata
metadata <- read_tsv(
  "input_files/STPN2309_metadata_all.tsv",
  show_col_types = FALSE
)

# Extract sample ID and tank
tank_mapping <- metadata %>%
  select(sampleID_STPN2309, rearing_tank) %>%
  distinct()

# Check for duplicate sample IDs
stopifnot(!anyDuplicated(tank_mapping$sampleID_STPN2309))

# Add tank information and calculate relative cytosine abundances
methylome_rel_con <- methylome %>%
  left_join(tank_mapping, by = "sampleID_STPN2309") %>%
  mutate(
    total_cytosine = dC + mdC + hmdC,
    dC_rel   = dC   / total_cytosine,
    mdC_rel  = mdC  / total_cytosine,
    hmdC_rel = hmdC / total_cytosine
  )

# Verify tank mapping
stopifnot(!anyNA(methylome_rel_con$rearing_tank))

# Check tank distribution
print(table(methylome_rel_con$diet, methylome_rel_con$rearing_tank))

# Save
write_tsv(
  methylome_rel_con,
  "input_files/methylome_for_dirichlet.tsv"
)

cat(
  "Done. Common samples:", nrow(methylome_rel_con),
  "\nSaved: methylome_for_dirichlet.tsv\n"
)
