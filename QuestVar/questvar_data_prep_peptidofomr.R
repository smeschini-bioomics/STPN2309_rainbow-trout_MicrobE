# SETTINGS
files <- c(
  midgut = "Midgut_peptidoform_Bonsai_batch_corrected.rds",
  liver  = "Liver_peptidoform_Bonsai_batch_corrected.rds"
)

OUTPUT_DIR <- "questvar_input_peptidoforms"

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# METADATA
meta <- readRDS("metadata_for_omics_data.rds")
metadata <- as.data.frame(meta$metadata)
required_cols <- c("diet", "day_categ")
stopifnot(
  all(required_cols %in% colnames(metadata)),
  !is.null(rownames(metadata)),
  !anyDuplicated(rownames(metadata))
)

#PROCESS EACH TISSUE
for (tissue in names(files)) {
  
  cat("\n========================================\n")
  cat("Processing:", tissue, "\n")
  cat("========================================\n")
  
  ## Load batch-corrected peptidoform matrix
  x <- readRDS(
    file.path("input_files", files[[tissue]])
  )
  
  x <- as.matrix(x)
  
  # Expected:
  # rows    = samples
  # columns = peptidoforms
  
  cat(
    "Original matrix:",
    nrow(x), "samples x",
    ncol(x), "peptidoforms\n"
  )
  
  # CHECKS
  stopifnot(
    !is.null(rownames(x)),
    !is.null(colnames(x)),
    !anyDuplicated(rownames(x)),
    !anyDuplicated(colnames(x)),
    all(rownames(x) %in% rownames(metadata)),
    is.numeric(x)
  )

  # MATCH METADATA

  md <- metadata[
    rownames(x),
    c("diet", "day_categ"),
    drop = FALSE
  ]
  
  md <- data.frame(
    sample_id = rownames(md),
    Tissue = tissue,
    diet = as.character(md$diet),
    day_categ = as.character(md$day_categ),
    row.names = NULL,
    check.names = FALSE
  )
  
  stopifnot(
    identical(md$sample_id, rownames(x)),
    !anyNA(md$diet),
    !anyNA(md$day_categ)
  )
  
  ## PREPARE QuEStVar MATRIX
  
  
  # QuEStVar:
  # rows    = peptidoforms
  # columns = samples
  
  # No additional normalization
  # No imputation
  # Missing values retained as NA
  
  x_qv <- t(x)
  
  qv_table <- data.frame(
    peptidoform_id = rownames(x_qv),
    x_qv,
    check.names = FALSE
  )
  
  # EXPORT
  write.table(
    qv_table,
    file = file.path(
      OUTPUT_DIR,
      paste0(tissue, "_peptidoforms.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
  
  write.table(
    md,
    file = file.path(
      OUTPUT_DIR,
      paste0(tissue, "_metadata.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )

  # SUMMARY
  cat(
    "QuEStVar matrix:",
    nrow(x_qv), "peptidoforms x",
    ncol(x_qv), "samples\n"
  )
  
  cat(
    "Missing values:",
    sum(is.na(x_qv)),
    "(",
    round(100 * mean(is.na(x_qv)), 2),
    "% )\n"
  )
  
  cat("\nValue range:\n")
  print(range(x_qv, na.rm = TRUE))
  
  cat("\nSamples by diet x day:\n")
  print(with(md, table(diet, day_categ)))
}