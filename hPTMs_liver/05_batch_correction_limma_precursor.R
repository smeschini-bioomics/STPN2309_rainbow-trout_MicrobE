suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
  library(dplyr)
})

set.seed(42)

# PATHS AND PARAMETERS
INPUT_MATRIX <- "process_matrix/Liver_peptidoform_Bonsai.rds"
METADATA_FILE <- "STPN2309_metadata_all.tsv"
OUTPUT_DIR <- "batch_correction_limma_peptidoform"
BATCH_COL <- "trout_liver_batch"
dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# IMPORT MATRIX AND METADATA
X <- readRDS(INPUT_MATRIX)
metadata <- read.delim(
  METADATA_FILE,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rownames(metadata) <- metadata$sampleID_STPN2309

stopifnot(
  is.matrix(X),
  is.numeric(X),
  !anyDuplicated(rownames(X)),
  !anyDuplicated(colnames(X)),
  all(c("diet", "day_categ", BATCH_COL) %in% names(metadata))
)

cat(
  "Input matrix:",
  nrow(X), "samples x",
  ncol(X), "peptidoforms\n"
)

# MATCH METADATA TO MATRIX
if (!all(rownames(X) %in% rownames(metadata))) {
  stop(
    "Unmatched samples: ",
    paste(
      setdiff(rownames(X), rownames(metadata)),
      collapse = ", "
    )
  )
}

meta <- metadata[
  rownames(X),
  ,
  drop = FALSE
]

stopifnot(
  identical(rownames(X), rownames(meta))
)

meta$diet <- factor(meta$diet, levels = c("NC", "HC"))
meta$day_categ <- factor(meta$day_categ)
meta[[BATCH_COL]] <- factor(meta[[BATCH_COL]])

stopifnot(
  !anyNA(meta$diet),
  !anyNA(meta$day_categ),
  !anyNA(meta[[BATCH_COL]]),
  nlevels(meta[[BATCH_COL]]) >= 2
)

# INSPECT BATCH DISTRIBUTION
cat("\nBatch x Diet\n")
print(
  table(meta[[BATCH_COL]], meta$diet)
)
cat("\nBatch x Day\n")
print(
  table(meta[[BATCH_COL]], meta$day_categ)
)

# CREATE BIOLOGICAL DESIGN MATRIX
# Preserve diet, day, and their interaction
design <- model.matrix(
  ~ diet * day_categ,
  data = meta
)

# Check that batch is not confounded with biological effects
batch_design <- model.matrix(
  ~ batch,
  data = data.frame(batch = meta[[BATCH_COL]])
)[, -1, drop = FALSE]

full_design <- cbind(
  design,
  batch_design
)

if (qr(full_design)$rank < ncol(full_design)) {
  stop(
    "Batch and biological design are confounded. ",
    "Cannot perform reliable batch correction."
  )
}

cat("\nDesign matrix has full rank.\n")

# REMOVE BATCH EFFECT
X_corrected <- limma::removeBatchEffect(
  x = t(X),
  batch = meta[[BATCH_COL]],
  design = design
)

# Restore samples x peptidoforms
X_corrected <- t(X_corrected)

# VALIDATE CORRECTED MATRIX
stopifnot(
  identical(dim(X), dim(X_corrected)),
  identical(rownames(X), rownames(X_corrected)),
  identical(colnames(X), colnames(X_corrected)),
  identical(is.na(X), is.na(X_corrected)),
  !any(is.infinite(X_corrected))
)

cat("\nBATCH CORRECTION SUMMARY\n")

cat(
  "Samples:", nrow(X_corrected), "\n",
  "Peptidoforms:", ncol(X_corrected), "\n",
  "Missing before:", sum(is.na(X)), "\n",
  "Missing after:", sum(is.na(X_corrected)), "\n"
)

# PCA BEFORE AND AFTER BATCH CORRECTION
pca_plot <- function(mat, title) {
  
  mat_pca <- mat
  
  # Mean-impute missing values for PCA visualization
  for (j in seq_len(ncol(mat_pca))) {
    
    missing <- is.na(mat_pca[, j])
    
    if (any(missing)) {
      mat_pca[missing, j] <- mean(
        mat_pca[, j],
        na.rm = TRUE
      )
    }
  }
  
  # Remove zero-variance features
  keep <- apply(
    mat_pca,
    2,
    function(x) sd(x) > 0
  )
  
  mat_pca <- mat_pca[, keep, drop = FALSE]
  
  pca <- prcomp(
    mat_pca,
    center = TRUE,
    scale. = TRUE
  )
  
  scores <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Batch = meta[[BATCH_COL]],
    Diet = meta$diet
  )
  
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  
  ggplot(
    scores,
    aes(
      x = PC1,
      y = PC2,
      color = Batch,
      shape = Diet
    )
  ) +
    geom_point(size = 2.8, alpha = 0.85) +
    labs(
      title = title,
      x = sprintf("PC1 (%.1f%%)", variance[1]),
      y = sprintf("PC2 (%.1f%%)", variance[2])
    ) +
    theme_bw(base_size = 13)
}

p_before <- pca_plot(
  X,
  "Liver peptidoforms - Before batch correction"
)

p_after <- pca_plot(
  X_corrected,
  "Liver peptidoforms - After batch correction"
)

print(p_before)
print(p_after)



# 9. EXPORT


saveRDS(
  X_corrected,
  file.path(
    OUTPUT_DIR,
    "Liver_peptidoform_Bonsai_batch_corrected.rds"
  )
)

ggsave(
  file.path(OUTPUT_DIR, "PCA_before_batch_correction.pdf"),
  p_before,
  width = 7,
  height = 5
)

ggsave(
  file.path(OUTPUT_DIR, "PCA_after_batch_correction.pdf"),
  p_after,
  width = 7,
  height = 5
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUTPUT_DIR, "sessionInfo.txt")
)
