library(readr)
library(dplyr)

# ============================================================
# 1. Load midgut methylome data
# ============================================================

methylome <- read_tsv(
  "input_files/methylome.tsv",
  show_col_types = FALSE
)

# ============================================================
# 2. Calculate relative cytosine abundances
# ============================================================

methylome_rel_con <- methylome %>%
  mutate(
    total_cytosine = dC + mdC + hmdC,
    dC_rel   = dC   / total_cytosine,
    mdC_rel  = mdC  / total_cytosine,
    hmdC_rel = hmdC / total_cytosine
  )

# ============================================================
# 3. Quality control
# ============================================================

# Verify tank information
stopifnot(!anyNA(methylome_rel_con$rearing_tank))

# Check tank distribution
print(
  table(
    methylome_rel_con$diet,
    methylome_rel_con$rearing_tank
  )
)

# Verify cytosine proportions
stopifnot(
  all(
    methylome_rel_con$total_cytosine > 0,
    na.rm = TRUE
  )
)

stopifnot(
  all(
    abs(
      methylome_rel_con$dC_rel +
        methylome_rel_con$mdC_rel +
        methylome_rel_con$hmdC_rel - 1
    ) < 1e-8,
    na.rm = TRUE
  )
)

# ============================================================
# 4. Save
# ============================================================

write_tsv(
  methylome_rel_con,
  "input_files/methylome_for_dirichlet.tsv"
)

cat(
  "Done. Samples:", nrow(methylome_rel_con),
  "\nSaved: methylome_for_dirichlet.tsv\n"
)