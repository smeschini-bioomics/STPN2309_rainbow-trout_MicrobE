files <- c(
  midgut = "midgut_proteome_filtered_batch_corrected_limma.rds",
  liver  = "liver_proteome_filtered_batch_corrected_limma.rds"
)

OUTPUT_DIR <- "questvar_input_proteome"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Metadata
meta <- readRDS("metadata_for_omics_data.rds")
metadata <- as.data.frame(meta$metadata)
if (is.null(rownames(metadata))) {
  stop("Metadata row names containing sample IDs are missing.")
}
# Check that required variables exist
required_cols <- c("diet", "day_categ")

missing_cols <- setdiff(required_cols, colnames(metadata))

if (length(missing_cols) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

# Extract each proteome
for (tissue in names(files)) {
  
  cat("\n========================================\n")
  cat("Processing:", tissue, "\n")
  cat("========================================\n")
  
  obj <- readRDS(
    file.path("input_files", files[[tissue]])
  )
  
  # Extract the filtered + normalized + batch-corrected matrix
  x <- obj[["proteome_batch_corrected_limma"]]
  
  x <- as.matrix(x)
  
  # Expected orientation:
  # rows    = samples
  # columns = proteins
  cat(
    "Original matrix:",
    nrow(x), "samples x",
    ncol(x), "proteins\n"
  )

  #checks
  if (is.null(rownames(x))) {
    stop(tissue, ": sample IDs are missing.")
  }
  
  if (is.null(colnames(x))) {
    stop(tissue, ": protein IDs are missing.")
  }
  
  if (anyDuplicated(rownames(x))) {
    stop(tissue, ": duplicated sample IDs.")
  }
  
  if (anyDuplicated(colnames(x))) {
    stop(tissue, ": duplicated protein IDs.")
  }
  
  # Confirm rows really correspond to samples
  if (!all(rownames(x) %in% rownames(metadata))) {
    
    missing_samples <- setdiff(
      rownames(x),
      rownames(metadata)
    )
    
    stop(
      tissue,
      ": some samples are absent from metadata: ",
      paste(missing_samples, collapse = ", ")
    )
  }
  
  # Metadata
  md <- metadata[
    rownames(x),
    c("diet", "day_categ"),
    drop = FALSE
  ]
  
  md <- data.frame(
    sample_id = rownames(md),
    Tissue    = tissue,
    diet      = as.character(md$diet),
    day_categ       = as.character(md$day_categ),
    row.names = NULL,
    check.names = FALSE
  )
  
  # Important sanity check:
  # metadata order must exactly match matrix rows
  stopifnot(
    identical(md$sample_id, rownames(x))
  )

  
  ## QuEStVar matrix
  # rows    = proteins/features
  # columns = replicate samples
  # NO NIPALS IMPUTATION
  # Missing values are retained as NA.
  
  x_qv <- t(x)
  
  qv_table <- data.frame(
    protein_id = rownames(x_qv),
    x_qv,
    check.names = FALSE
  )

  # Write files
  write.table(
    qv_table,
    file = file.path(
      OUTPUT_DIR,
      paste0(tissue, "_proteome.tsv")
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

  # Summary
  cat(
    "QuEStVar matrix:",
    nrow(x_qv), "proteins x",
    ncol(x_qv), "samples\n"
  )
  
  cat(
    "Missing values:",
    sum(is.na(x_qv)),
    "(",
    round(100 * mean(is.na(x_qv)), 2),
    "% )\n"
  )
  
  cat(
    "Metadata:",
    nrow(md), "samples\n"
  )
  
  cat("\nSamples by diet x day_categ:\n")
  
  print(
    with(md, table(diet, day_categ))
  )
}
