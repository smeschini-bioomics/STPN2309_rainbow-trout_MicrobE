library(tidyverse)
library(data.table)


# LOAD METADATA AND PTM TABLE

metadata <- as.data.frame(fread("STPN2309_metadata_all.tsv"))
rownames(metadata) <- metadata[[1]]
metadata <- metadata[, -1, drop = FALSE]

ptm_table <- read.csv(
  "output_files/20261020_TroutGut_hPTM_usage_H3H4.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  all(c("PTM", "Histone_family", "Modification") %in% names(ptm_table)),
  "sampleID_hPTMs_gut" %in% names(metadata),
  !anyDuplicated(ptm_table$PTM)
)



# SELECT PTMs TO KEEP AND BUILD SAMPLES × FEATURES MATRIX
mods_to_keep <- c("ac", "me2", "me3", "bu/me1", "cr", "me1*", "la")

parts <- str_match(
  ptm_table$PTM,
  "^(H[34])_([^|]+)\\|([^|]+)\\|([^|]+)$"
)

stopifnot(!anyNA(parts[, 1]))

keep <- parts[, 5] %in% mods_to_keep

sample_cols <- setdiff(
  names(ptm_table),
  c("PTM", "Histone_family", "Modification")
)

stopifnot(
  any(keep),
  all(vapply(ptm_table[sample_cols], is.numeric, logical(1)))
)

X <- t(as.matrix(ptm_table[keep, sample_cols, drop = FALSE]))

# Compact labels: H3K27me1*
colnames(X) <- paste0(
  parts[keep, 2], parts[keep, 3],
  parts[keep, 4], parts[keep, 5]
)

stopifnot(!anyDuplicated(colnames(X)))

# COLLAPSE SHARED SIGNALS
n_before <- ncol(X)

key <- apply(round(X, 6), 2, function(v) {
  paste(
    ifelse(is.na(v), "NA", sprintf("%.6f", v)),
    collapse = ";"
  )
})

groups <- lapply(unique(key), function(k) which(key == k))

collapsed_names <- vapply(
  groups,
  function(idx) paste(colnames(X)[idx], collapse = "|"),
  character(1)
)

X <- X[, vapply(groups, `[`, integer(1), 1L), drop = FALSE]
colnames(X) <- collapsed_names

cat("Before collapsing:", n_before, "| After:", ncol(X), "\n")


# FILTER MISSINGNESS
missing_rate <- colMeans(is.na(X))

plot(
  missing_rate,
  type = "h",
  xlab = "Feature index",
  ylab = "Missing proportion",
  main = "PTM missingness"
)
abline(h = 0.30, col = "red", lty = 2)

X <- X[, missing_rate <= 0.30, drop = FALSE]
stopifnot(ncol(X) > 0L)

# MATCH SAMPLE NAMES TO METADATA

metadata$sampleID_hPTMs_gut <- sub(
  "^X", "", metadata$sampleID_hPTMs_gut
)
ids <- as.character(metadata$sampleID_hPTMs_gut)
valid <- !is.na(ids) & nzchar(ids)

stopifnot(!anyDuplicated(ids[valid]))

sample_map <- setNames(rownames(metadata)[valid], ids[valid])
new_names <- unname(sample_map[rownames(X)])

if (anyNA(new_names)) {
  print(rownames(X)[is.na(new_names)])
  stop("Resolve these unmatched sample IDs before saving.")
}

stopifnot(!anyDuplicated(new_names))
rownames(X) <- new_names


# FINAL CHECKS AND SAVE
H3_H4_midgut <- X

stopifnot(
  is.numeric(H3_H4_midgut),
  !any(is.infinite(H3_H4_midgut)),
  all(colMeans(is.na(H3_H4_midgut)) <= 0.30),
  all(rownames(H3_H4_midgut) %in% rownames(metadata))
)

cat(
  "Samples:", nrow(H3_H4_midgut),
  "| Features:", ncol(H3_H4_midgut),
  "| Missing (%):", round(100 * mean(is.na(H3_H4_midgut)), 2),
  "\n"
)

OUTDIR <- "process_matrix"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  H3_H4_midgut,
  file.path(OUTDIR, "H3_H4_midgut.rds")
)
