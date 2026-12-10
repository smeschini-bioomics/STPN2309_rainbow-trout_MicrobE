library(ggplot2)
library(dplyr)
library(patchwork)
library(data.table)
library(ggExtra)

# Output directory
OUTDIR <- "batch_effect_pca_exploration"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# INPUTS
INPUT_FILE    <- "process_matrix/H3_H4_liver.rds"
METADATA_FILE <- "STPN2309_metadata_all.tsv"

SAMPLE_ID_COL <- "sample_id"
DIET_COL      <- "diet"
DAY_COL       <- "day_categ"
TANK_COL      <- "rearing_tank"
BATCH_COL     <- "trout_liver_batch"

DIETS_TO_KEEP <- c("NC", "HC")

# LOAD MATRIX AND METADATA
ptm_df <- as.data.frame(readRDS(INPUT_FILE))

meta_df <- fread(METADATA_FILE) %>%
  as.data.frame()

rownames(meta_df) <- meta_df[[1]]
meta_df <- meta_df[, -1, drop = FALSE]

if (!SAMPLE_ID_COL %in% colnames(meta_df)) {
  meta_df[[SAMPLE_ID_COL]] <- rownames(meta_df)
}

required_cols <- c(
  SAMPLE_ID_COL,
  DIET_COL,
  DAY_COL,
  TANK_COL,
  BATCH_COL
)

missing_cols <- setdiff(required_cols, colnames(meta_df))

if (length(missing_cols) > 0) {
  stop(
    "Missing metadata column(s): ",
    paste(missing_cols, collapse = ", ")
  )
}

# FILTER AND ALIGN SAMPLES
meta_df <- meta_df %>%
  mutate(
    across(
      all_of(required_cols),
      ~ trimws(as.character(.x))
    )
  ) %>%
  filter(.data[[DIET_COL]] %in% DIETS_TO_KEEP)

common_ids <- intersect(rownames(ptm_df), meta_df[[SAMPLE_ID_COL]])

if (length(common_ids) == 0) {
  stop("No shared sample IDs between PTM matrix and metadata.")
}

common_ids <- sort(common_ids)

ptm_df <- ptm_df[common_ids, , drop = FALSE]

meta_df <- meta_df[
  match(common_ids, meta_df[[SAMPLE_ID_COL]]),
  ,
  drop = FALSE
]

stopifnot(identical(rownames(ptm_df), meta_df[[SAMPLE_ID_COL]]))


# PREPARE MATRIX FOR PCA
ptm_df[] <- lapply(ptm_df, as.numeric)

# Remove PTMs with <= 1 observed value
ptm_df <- ptm_df[
  ,
  colSums(!is.na(ptm_df)) > 1,
  drop = FALSE
]

# Remove constant PTMs
is_constant <- vapply(
  ptm_df,
  function(x) {
    x <- x[!is.na(x)]
    length(x) < 2 || sd(x) < 1e-8
  },
  logical(1)
)

ptm_df <- ptm_df[, !is_constant, drop = FALSE]

# Median imputation, only for PCA visualization
for (j in seq_len(ncol(ptm_df))) {
  ptm_df[[j]][is.na(ptm_df[[j]])] <- median(
    ptm_df[[j]],
    na.rm = TRUE
  )
}

# PCA
pca_res <- prcomp(
  ptm_df,
  center = TRUE,
  scale. = TRUE
)

variance_explained <- 100 * (
  pca_res$sdev^2 / sum(pca_res$sdev^2)
)

scores_df <- as.data.frame(pca_res$x) %>%
  mutate(sample_id = rownames(.)) %>%
  left_join(
    meta_df,
    by = setNames(SAMPLE_ID_COL, "sample_id")
  ) %>%
  mutate(
    !!DIET_COL := factor(.data[[DIET_COL]], levels = DIETS_TO_KEEP),
    !!DAY_COL := factor(
      .data[[DAY_COL]],
      levels = c(
        "day_01", "day_02", "day_03", "day_04",
        "day_10", "day_15", "day_22"
      )
    ),
    !!TANK_COL := factor(.data[[TANK_COL]]),
    !!BATCH_COL := factor(.data[[BATCH_COL]])
  )

pc1_lab <- paste0("PC1 (", sprintf("%.1f", variance_explained[1]), "%)")
pc2_lab <- paste0("PC2 (", sprintf("%.1f", variance_explained[2]), "%)")


# PCA + DENSITY PANEL FUNCTION
make_pca_density_plot <- function(scores_df, group_var, group_label) {
  
  p <- ggplot(
    scores_df,
    aes(
      x = PC1,
      y = PC2,
      colour = .data[[group_var]]
    )
  ) +
    geom_point(size = 3, alpha = 0.5) +
    labs(
      title = paste("PCA coloured by", group_label),
      x = pc1_lab,
      y = pc2_lab,
      colour = group_label
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold")
    )
  
  ggExtra::ggMarginal(
    p,
    type = "density",
    groupColour = TRUE,
    groupFill = TRUE,
    alpha = 0.10,
    size = 4
  )
}

p_diet <- make_pca_density_plot(
  scores_df,
  group_var = DIET_COL,
  group_label = "Diet"
)

p_day <- make_pca_density_plot(
  scores_df,
  group_var = DAY_COL,
  group_label = "Day"
)

p_tank <- make_pca_density_plot(
  scores_df,
  group_var = TANK_COL,
  group_label = "Rearing tank"
)

p_batch <- make_pca_density_plot(
  scores_df,
  group_var = BATCH_COL,
  group_label = "Gut hPTM batch"
)

p_diet
p_day
p_tank
p_batch

ggsave(
  file.path(OUTDIR, "PCA_marginal_density_by_diet.pdf"),
  plot = p_diet,
  width = 8,
  height = 6
)

ggsave(
  file.path(OUTDIR, "PCA_marginal_density_by_day.pdf"),
  plot = p_day,
  width = 8,
  height = 6
)

ggsave(
  file.path(OUTDIR, "PCA_marginal_density_by_rearing_tank.pdf"),
  plot = p_tank,
  width = 8,
  height = 6
)

ggsave(
  file.path(OUTDIR, "PCA_marginal_density_by_trout_liver_batch.pdf"),
  plot = p_batch,
  width = 8,
  height = 6
)

# BATCH-EFFECT ASSESSMENT
library(vegan)

BATCH_REPORT <- file.path(
  OUTDIR,
  "batch_effect_assessment_liver_hPTM.txt"
)

# Standardize PTMs before Euclidean-distance analyses
ptm_for_test <- scale(ptm_df, center = TRUE, scale = TRUE)
dist_ptm <- dist(ptm_for_test, method = "euclidean")


# Unadjusted batch association
set.seed(123)

permanova_batch <- vegan::adonis2(
  dist_ptm ~ trout_liver_batch,
  data = meta_df,
  permutations = 9999
)


# Homogeneity of multivariate dispersion

disp_batch <- vegan::betadisper(
  dist_ptm,
  group = meta_df$trout_liver_batch
)

disp_batch_anova <- anova(disp_batch)

set.seed(123)

disp_batch_perm <- permutest(
  disp_batch,
  permutations = 9999
)


# Independent diet, day, and batch effects

set.seed(123)

permanova_adjusted <- vegan::adonis2(
  dist_ptm ~ diet + day_categ + trout_liver_batch,
  data = meta_df,
  permutations = 9999,
  by = "margin"
)


# Batch × day allocation

tab_batch_day <- table(
  meta_df$trout_liver_batch,
  meta_df$day_categ
)

set.seed(123)

batch_day_test <- chisq.test(
  tab_batch_day,
  simulate.p.value = TRUE,
  B = 9999
)


# Batch × Diet-by-Day allocation

tab_batch_design <- table(
  meta_df$trout_liver_batch,
  interaction(meta_df$diet, meta_df$day_categ)
)

set.seed(123)

batch_design_test <- chisq.test(
  tab_batch_design,
  simulate.p.value = TRUE,
  B = 9999
)


# Check estimability of batch-adjusted model

design_check <- model.matrix(
  ~ trout_liver_batch + diet * day_categ,
  data = meta_df
)

design_rank <- c(
  n_model_columns = ncol(design_check),
  model_rank = qr(design_check)$rank
)


# Export statistical results
report_lines <- capture.output({
  
  cat("Liver hPTM batch-effect assessment\n\n")
  
  cat("Samples:", nrow(ptm_df), "\n")
  cat("PTMs:", ncol(ptm_df), "\n")
  cat("Distance: Euclidean on standardized PTM values\n")
  cat("Permutations: 9999\n")
  
  cat("\nUnadjusted batch association\n")
  print(permanova_batch)
  
  cat("\nMultivariate dispersion by batch\n")
  print(disp_batch_anova)
  print(disp_batch_perm)
  
  cat("\nMarginal PERMANOVA: diet + day + batch\n")
  print(permanova_adjusted)
  
  cat("\nBatch × sampling-day allocation\n")
  print(tab_batch_day)
  print(batch_day_test)
  
  cat("\nBatch × diet-by-day allocation\n")
  print(tab_batch_design)
  print(batch_design_test)
  
  cat("\nModel estimability\n")
  print(design_rank)
})

writeLines(report_lines, BATCH_REPORT)