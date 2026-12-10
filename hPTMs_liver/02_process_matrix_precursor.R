library(data.table)

# IMPORT METADATA
metadata <- fread(
  "STPN2309_metadata_all.tsv",
  data.table = FALSE
)

rownames(metadata) <- metadata[[1]]
metadata <- metadata[, -1, drop = FALSE]

metadata$day_categ    <- as.factor(metadata$day_categ)
metadata$rearing_tank <- as.factor(metadata$rearing_tank)
metadata$diet         <- as.factor(metadata$diet)
metadata$group        <- as.factor(metadata$group)
metadata$diet_phase   <- as.factor(metadata$diet_phase)

# IMPORT NORMALIZED LIVER PEPTIDOFORM DATA
df <- read.csv(
  "output_files/20261020_TroutLiver_precursor_usage_all.csv",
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

# Identify liver sample columns using metadata
liver_ids <- sub(
  "^X", "",
  as.character(metadata$sampleID_hPTMs_liver)
)

liver_ids <- liver_ids[
  !is.na(liver_ids) & nzchar(liver_ids)
]

sample_cols <- names(df)[
  names(df) %in% liver_ids
]

stopifnot(
  length(sample_cols) > 0L,
  !anyDuplicated(sample_cols)
)

cat("Liver samples identified:", length(sample_cols), "\n")

# Create numerical matrix
histones_peptidoform <- as.matrix(
  df[, sample_cols, drop = FALSE]
)

storage.mode(histones_peptidoform) <- "numeric"

rownames(histones_peptidoform) <- feature_names

# Transpose: samples x peptidoforms
histones_peptidoform <- t(histones_peptidoform)

cat(
  "Initial matrix:",
  nrow(histones_peptidoform), "samples x",
  ncol(histones_peptidoform), "peptidoforms\n"
)

# MATCH SAMPLE NAMES TO METADATA
metadata$sampleID_hPTMs_liver <- sub(
  "^X", "", metadata$sampleID_hPTMs_liver
)

ids <- as.character(metadata$sampleID_hPTMs_liver)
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

cat(
  "Successfully matched:",
  length(new_names),
  "samples\n"
)

# BONSAI MATRIX - ALL CORE HISTONES
na_rate <- colMeans(is.na(histones_peptidoform))
NA_THRESHOLD <- 0.30
keep_features <- na_rate <= NA_THRESHOLD
histones_peptidoform_filtered <-
  histones_peptidoform[
    ,
    keep_features,
    drop = FALSE
  ]

cat(
  "\nBONSAI MATRIX\n",
  nrow(histones_peptidoform_filtered), "samples x",
  ncol(histones_peptidoform_filtered), "peptidoforms\n"
)

cat(
  "Peptidoforms removed:",
  sum(!keep_features), "\n"
)

cat(
  "Remaining missingness:",
  round(
    mean(is.na(histones_peptidoform_filtered)) * 100,
    2
  ),
  "%\n"
)


# EXPORT
OUTDIR <- "process_matrix"
dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# Bonsai: H2A/H2B/H3/H4, 30% missingness filter
saveRDS(
  histones_peptidoform_filtered,
  file.path(
    OUTDIR,
    "liver_peptidoform_Bonsai.rds"
  )
)
