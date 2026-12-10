library(QFeatures)
library(msqrob2)
library(SummarizedExperiment)
library(tidyverse)

# IMPORT THE NEW MAPPED CSV
df <- read.csv(
  "input_files/20261020_TroutLiver_precursors_raw_curated_PTMmapped.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Retain only core histones
df <- df[
  df$Histone_family %in% c("H2A", "H2B", "H3", "H4"),
  ,
  drop = FALSE
]
# Use sequence-based family assignments
df$Master_Protein <- df$Histone_family
# Automatically identify sample abundance columns
last_annotation <- match("PTM_reference_final", names(df))
stopifnot(
  !is.na(last_annotation),
  last_annotation < ncol(df)
)

# Identify sample abundance columns only
ecols <- which(
  grepl("^260220_TroutLiver_Histones_", names(df))
)

cat("Samples detected:", length(ecols), "\n")

stopifnot(
  length(ecols) > 0L,
  all(c(
    "Precursor", "Description", "Histone_family",
    "PTM_reference_final"
  ) %in% names(df)),
  !anyDuplicated(df$Precursor)
)

cat("Samples detected:", length(ecols), "\n")
print(names(df)[ecols])

# Use sequence-based family assignments
df$Master_Protein <- df$Histone_family

# Stop if other unresolved families remain
stopifnot(
  all(df$Master_Protein %in% c("H2A", "H2B", "H3", "H4"))
)

df <- df[order(df$Master_Protein), ]

# Precursor retains sequence, original modifications and charge
pe <- readQFeatures(
  df,
  quantCols = ecols,
  name = "peptidoformRaw",
  fnames = "Precursor"
)

# RAW ZEROS TO NA AND 50% OBSERVATION FILTER
pe <- zeroIsNA(pe, i = "peptidoformRaw")

mat <- assay(pe[["peptidoformRaw"]])

rowData(pe[["peptidoformRaw"]])$nObserved <-
  rowSums(!is.na(mat))

min_observed <- ceiling(0.5 * ncol(mat))

rowData(pe[["peptidoformRaw"]])$keep_feature <-
  rowData(pe[["peptidoformRaw"]])$nObserved >= min_observed

pe <- filterFeatures(
  pe,
  ~ keep_feature,
  i = "peptidoformRaw",
  keep = TRUE
)

print(nrow(pe[["peptidoformRaw"]]))

# LOG2 TRANSFORMATION AND MEDIAN CENTERING
pe <- logTransform(
  pe,
  i = "peptidoformRaw",
  base = 2,
  name = "peptidoformLog"
)

pe <- QFeatures::normalize(
  pe,
  i = "peptidoformLog",
  method = "center.median",
  name = "peptidoform"
)

limma::plotDensities(
  assay(pe[["peptidoform"]]),
  legend = FALSE,
  main = "Before protein subtraction"
)

# ROBUST HISTONE-FAMILY SUMMARIZATION
pe <- aggregateFeatures(
  pe,
  i = "peptidoform",
  fcol = "Master_Protein",
  maxit = 500,
  name = "proteinRobust",
  fun = MsCoreUtils::robustSummary
)

# SUBTRACT THE CORRESPONDING PROTEIN ABUNDANCE
y_new <- NULL
rowdata <- NULL
prots <- unique(rowData(pe[["peptidoform"]])$Master_Protein)
for (prot in prots) {
  
  pe_sub <- pe[["peptidoform"]][
    rowData(pe[["peptidoform"]])$Master_Protein == prot,
    ,
    drop = FALSE
  ]
  
  protein_values <- assay(pe[["proteinRobust"]])[
    prot,
    colnames(pe_sub)
  ]
  
  y_scale <- base::scale(
    assay(pe_sub),
    center = protein_values,
    scale = FALSE
  )
  
  y_new <- rbind(y_new, y_scale)
  rowdata <- rbind(rowdata, as.data.frame(rowData(pe_sub)))
}

y_assay <- SummarizedExperiment(
  assays = list(abundance = as.matrix(y_new)),
  rowData = S4Vectors::DataFrame(rowdata),
  colData = colData(pe[["peptidoform"]])
)

# Remove only entirely missing rows
y_assay <- y_assay[
  rowSums(!is.na(assay(y_assay))) > 0,
  ,
  drop = FALSE
]

pe <- addAssay(pe, y_assay, name = "peptidoformNorm")

limma::plotDensities(
  assay(pe[["peptidoformNorm"]]),
  legend = FALSE,
  main = "After protein subtraction"
)

boxplot(
  assay(pe[["peptidoformNorm"]]),
  main = "After protein subtraction",
  ylab = "Corrected log2 abundance"
)

# ASSOCIATE PRECURSORS WITH EXACT MAPPED PTM TOKENS
rd <- as.data.frame(rowData(pe[["peptidoformNorm"]]))
mat <- assay(pe[["peptidoformNorm"]])

ptm_map <- tibble(
  feature_index = seq_len(nrow(rd)),
  Protein = rd$Master_Protein,
  modification = rd$PTM_reference_final
) |>
  filter(
    !is.na(modification),
    nzchar(trimws(modification)),
    modification != "unmodified"
  ) |>
  tidyr::separate_rows(modification, sep = ";") |>
  mutate(
    modification = trimws(modification),
    PTM = paste(Protein, modification, sep = "_")
  ) |>
  distinct(feature_index, Protein, modification, PTM)

# Exact token matching preserves:
ptm_info <- ptm_map |>
  distinct(PTM, Protein, modification)

stopifnot(nrow(ptm_info) > 0L)

# ROBUST PTM SUMMARIZATION
ptm_x_assay <- t(vapply(
  ptm_info$PTM,
  function(current_ptm) {
    
    idx <- ptm_map$feature_index[
      ptm_map$PTM == current_ptm
    ]
    
    y <- mat[idx, , drop = FALSE]
    
    if (any(is.finite(y))) {
      as.numeric(MsCoreUtils::robustSummary(y, maxit = 500))
    } else {
      rep(NA_real_, ncol(y))
    }
  },
  FUN.VALUE = numeric(ncol(mat))
))

rownames(ptm_x_assay) <- ptm_info$PTM
colnames(ptm_x_assay) <- colnames(mat)

# CREATE THE PTM OBJECT
ptm_rd <- S4Vectors::DataFrame(
  Protein = ptm_info$Protein,
  modification = ptm_info$modification,
  row.names = ptm_info$PTM
)

ptm_se <- SummarizedExperiment(
  assays = list(abundance = ptm_x_assay),
  rowData = ptm_rd,
  colData = colData(pe[["peptidoformNorm"]])
)

ptm <- QFeatures::QFeatures(
  list(ptm = ptm_se),
  colData = colData(pe)
)

# EXPORT ANNOTATED PRECURSOR AND PTM TABLES
OUTDIR <- "output_files"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Precursor annotations
pep_se <- pe[["peptidoformNorm"]]
pep_rd <- as.data.frame(rowData(pep_se))

# Precursor identifiers already standardized by processMods()
precursor_final <- rownames(pep_se)

stopifnot(
  !anyDuplicated(precursor_final),
  !any(grepl("\\[(Me|Me2|Me3|Ac|Bu|Cr|Lac|Prop)\\]",
             precursor_final))
)

cat("Precursors:", length(precursor_final), "\n")

pep_export <- data.frame(
  Precursor = precursor_final,
  Precursor_original = rownames(pep_se),
  Histone_family = pep_rd$Master_Protein,
  Sequence = pep_rd$Sequence,
  Charge = pep_rd$Charge,
  PTM_reference_final = pep_rd$PTM_reference_final,
  assay(pep_se),
  check.names = FALSE,
  row.names = NULL
)

# PTM annotations: already summarized using final PTM labels
ptm_se <- ptm[["ptm"]]
ptm_rd <- as.data.frame(rowData(ptm_se))

ptm_export <- data.frame(
  PTM = rownames(ptm_se),
  Histone_family = ptm_rd$Protein,
  Modification = ptm_rd$modification,
  assay(ptm_se),
  check.names = FALSE,
  row.names = NULL
)

# All core histones
write.csv(
  pep_export,
  file.path(OUTDIR, "20261020_TroutLiver_precursor_usage_all.csv"),
  row.names = FALSE
)

write.csv(
  ptm_export,
  file.path(OUTDIR, "20261020_TroutLiver_hPTM_usage_all.csv"),
  row.names = FALSE
)

# H3/H4 subsets
write.csv(
  pep_export[
    pep_export$Histone_family %in% c("H3", "H4"),
    ,
    drop = FALSE
  ],
  file.path(OUTDIR, "20261020_TroutLiver_precursor_usage_H3H4.csv"),
  row.names = FALSE
)

write.csv(
  ptm_export[
    ptm_export$Histone_family %in% c("H3", "H4"),
    ,
    drop = FALSE
  ],
  file.path(OUTDIR, "20261020_TroutLiver_hPTM_usage_H3H4.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUTDIR, "sessionInfo.txt")
)