# Midgut histone peptidoform matrix preprocessing

library(data.table)

# Import metadata
metadata <- fread(
  "STPN2309_metadata_all.tsv",
  data.table = FALSE
)

rownames(metadata) <- metadata[[1]]
metadata <- metadata[, -1, drop = FALSE]

# Import normalized peptidoform data
df <- read.csv(
  "output_files/20261020_TroutGut_precursor_usage_all.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Retain all core histones
df <- df[
  df$Histone_family %in% c("H2A", "H2B", "H3", "H4"),
  ,
  drop = FALSE
]

# Use curated precursor annotations
feature_names <- df$Precursor

stopifnot(
  !anyNA(feature_names),
  !anyDuplicated(feature_names)
)

# Select quantitative sample columns
sample_cols <- grep("240816", names(df), value = TRUE)

stopifnot(length(sample_cols) > 0L)

histones_peptidoform <- as.matrix(
  df[, sample_cols, drop = FALSE]
)

storage.mode(histones_peptidoform) <- "numeric"

rownames(histones_peptidoform) <- feature_names

# Samples x peptidoforms
histones_peptidoform <- t(histones_peptidoform)

cat(
  "Initial matrix:",
  nrow(histones_peptidoform), "samples x",
  ncol(histones_peptidoform), "peptidoforms\n"
)

# Match sample names to metadata
metadata$sampleID_hPTMs_gut <- sub(
  "^X", "", metadata$sampleID_hPTMs_gut
)

ids <- as.character(metadata$sampleID_hPTMs_gut)
valid <- !is.na(ids) & nzchar(ids)

stopifnot(!anyDuplicated(ids[valid]))

sample_map <- setNames(rownames(metadata)[valid], ids[valid])

new_names <- unname(
  sample_map[rownames(histones_peptidoform)]
)

if (anyNA(new_names)) {
  print(rownames(histones_peptidoform)[is.na(new_names)])
  stop("Resolve these unmatched sample IDs before saving.")
}

stopifnot(!anyDuplicated(new_names))

rownames(histones_peptidoform) <- new_names

# Filter peptidoforms by missingness
NA_THRESHOLD <- 0.30

na_rate <- colMeans(is.na(histones_peptidoform))

keep_features <- na_rate <= NA_THRESHOLD

histones_peptidoform_filtered <- histones_peptidoform[
  ,
  keep_features,
  drop = FALSE
]

cat(
  "Peptidoforms removed:",
  sum(!keep_features), "\n"
)

# Final validation
stopifnot(
  is.numeric(histones_peptidoform_filtered),
  ncol(histones_peptidoform_filtered) > 0L,
  !any(is.infinite(histones_peptidoform_filtered)),
  !anyDuplicated(rownames(histones_peptidoform_filtered)),
  !anyDuplicated(colnames(histones_peptidoform_filtered)),
  all(colMeans(is.na(histones_peptidoform_filtered)) <= NA_THRESHOLD),
  all(rownames(histones_peptidoform_filtered) %in% rownames(metadata))
)

cat(
  "Samples:", nrow(histones_peptidoform_filtered),
  "| Peptidoforms:", ncol(histones_peptidoform_filtered),
  "| Missing (%):",
  round(100 * mean(is.na(histones_peptidoform_filtered)), 2),
  "\n"
)

# Export matrix
OUTDIR <- "process_matrix"

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  histones_peptidoform_filtered,
  file.path(
    OUTDIR,
    "Midgut_peptidoform_Bonsai.rds"
  )
)