# Cluster training

# PYTHON ENVIRONMENT
suppressPackageStartupMessages({
  library(reticulate)
})
py <- path.expand("~/mofa_venv/bin/python")
stopifnot(file.exists(py))
use_python(
  py,
  required = TRUE
)
py_config()



# LIBRARIES
suppressPackageStartupMessages({
  library(MOFA2)
  library(tibble)
  library(dplyr)
})

# COMMAND-LINE ARGUMENTS
args <- commandArgs(
  trailingOnly = TRUE
)
if (length(args) != 2L) {
  stop(
    "Usage: Rscript train_mofa_cluster.R <K> <seed>"
  )
}

K <- as.integer(args[1])
seed <- as.integer(args[2])

if (
  is.na(K) ||
  !K %in% c(10, 15, 20, 25)
) {
  stop("K must be 10, 15, 20 or 25.")
}

if (
  is.na(seed) ||
  seed < 0L
) {
  stop("Invalid random seed.")
}

set.seed(seed)



# INPUT FILES
INPUT_VIEWS <- "views.rds"
INPUT_METADATA <- "covariates.rds"
OUTPUT_DIR <- "mofa_models_zscore_no-scale_views"



# LOAD DATA
mofa_data <- readRDS(
  INPUT_VIEWS
)
meta_common <- readRDS(
  INPUT_METADATA
)
stopifnot(
  is.list(mofa_data),
  length(mofa_data) > 0,
  !is.null(rownames(meta_common))
)

cat("\n========================================\n")
cat("MOFA2 MULTI-OMICS - Z-SCORED DATA\n")
cat("========================================\n")

cat("\nNumber of views:", length(mofa_data), "\n")

cat("\nView dimensions:\n")

for (view_name in names(mofa_data)) {
  
  x <- mofa_data[[view_name]]
  
  cat(
    view_name,
    ":",
    nrow(x),
    "features x",
    ncol(x),
    "samples\n"
  )
}



# VALIDATE DATA
samples <- colnames(
  mofa_data[[1]]
)
stopifnot(
  !anyDuplicated(samples),
  !anyNA(samples)
)

for (view_name in names(mofa_data)) {
  
  x <- mofa_data[[view_name]]
  
  stopifnot(
    is.matrix(x) || is.data.frame(x),
    identical(colnames(x), samples),
    !anyDuplicated(rownames(x)),
    all(is.finite(as.matrix(x)[!is.na(x)]))
  )
}

stopifnot(
  identical(
    rownames(meta_common),
    samples
  )
)

cat("\nSamples:", length(samples), "\n")

cat("\nMissing values by view:\n")

for (view_name in names(mofa_data)) {
  
  x <- mofa_data[[view_name]]
  
  missing_pct <- mean(is.na(x)) * 100
  
  cat(
    view_name,
    ":",
    round(missing_pct, 2),
    "%\n"
  )
}



# SAMPLE METADATA

meta_common$diet <- as.factor(
  meta_common$diet
)
meta_common2 <- meta_common
meta_common2$sample <- rownames(
  meta_common2
)

# CREATE MOFA OBJECT
mofa <- create_mofa(
  mofa_data
)
# Match metadata to actual MOFA sample order
mofa_samples <- unlist(
  samples_names(mofa),
  use.names = FALSE
)
meta_common2 <- meta_common2[
  match(
    mofa_samples,
    meta_common2$sample
  ),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    meta_common2$sample,
    mofa_samples
  )
)

samples_metadata(mofa) <- meta_common2

cat("\nMOFA structure:\n")

print(mofa)



# DATA OPTIONS
data_opts <- get_default_data_options(
  mofa
)
data_opts$scale_views <- FALSE

# One group; no group scaling required
data_opts$scale_groups <- FALSE

# MODEL OPTIONS
model_opts <- get_default_model_options(
  mofa
)
model_opts$num_factors <- K
model_opts$spikeslab_factors <- FALSE
model_opts$spikeslab_weights <- TRUE

# TRAINING OPTIONS
train_opts <- get_default_training_options(
  mofa
)
train_opts$convergence_mode <- "slow"
train_opts$seed <- seed
train_opts$maxiter <- 5000
train_opts$weight_views <- TRUE
train_opts$verbose <- TRUE

# No GPU on cluster
train_opts$gpu_mode <- FALSE

# OUTPUT DIRECTORY
model_dir <- file.path(
  OUTPUT_DIR,
  sprintf("K%d", K)
)
dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

outfile <- file.path(
  model_dir,
  sprintf(
    "K%d_rs%d.hdf5",
    K,
    seed
  )
)

# Avoid overwriting existing models

if (file.exists(outfile)) {
  stop(
    "Output already exists: ",
    outfile
  )
}


# PREPARE MOFA
MOFAobject <- prepare_mofa(
  object = mofa,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)

# TRAIN MOFA
MOFAobject.trained <- run_mofa(
  MOFAobject,
  outfile = outfile,
  use_basilisk = FALSE
)

# SAVE SESSION INFORMATION
session_file <- file.path(
  model_dir,
  sprintf(
    "K%d_rs%d_sessionInfo.txt",
    K,
    seed
  )
)
writeLines(
  capture.output(sessionInfo()),
  con = session_file
)