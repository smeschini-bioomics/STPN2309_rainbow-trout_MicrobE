suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(readr)
  library(data.table)
  library(glmmTMB)
  library(DHARMa)
  library(emmeans)
  library(broom.mixed)
  library(stringr)
  library(ggplot2)
  library(ggtree)
  library(cowplot)
})


# Input data
histone_data <- readRDS(
  "process_matrix/H3_H4_liver.rds"
) %>%
  as.data.frame()

histone_metadata <- data.table::fread(
  "STPN2309_metadata_all.tsv"
) %>%
  as.data.frame()

rownames(histone_metadata) <- histone_metadata[[1]]
histone_metadata <- histone_metadata[, -1, drop = FALSE]


# Settings and output directories
BATCH_FIXED_COL <- "trout_liver_batch"
DAY_LEVELS <- c(
  "day_01", "day_02", "day_03", "day_04",
  "day_10", "day_15", "day_22"
)
output_root <- "liver_selected_Gaussian_Student_t_variance_tank"
fits_dir <- file.path(output_root, "fits")
summary_dir <- file.path(output_root, "summary_tables")
diagnostic_dir <- file.path(output_root, "DHARMa_diagnostics")

for (folder in c(fits_dir, summary_dir, diagnostic_dir)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}


# Align samples
common_ids <- sort(
  intersect(
    rownames(histone_data),
    rownames(histone_metadata)
  )
)

if (length(common_ids) == 0) {
  stop("No shared sample IDs between the hPTM matrix and metadata.")
}

histone_data <- histone_data[
  common_ids,
  ,
  drop = FALSE
]

histone_metadata <- histone_metadata[
  common_ids,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(histone_data),
    rownames(histone_metadata)
  )
)

histone_metadata <- histone_metadata %>%
  filter(
    diet %in% c("NC", "HC")
  )

if (nrow(histone_metadata) == 0) {
  stop("No NC/HC samples remain after filtering.")
}

histone_data <- histone_data[
  rownames(histone_metadata),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(histone_data),
    rownames(histone_metadata)
  )
)

required_metadata <- c(
  "diet",
  "day_categ",
  "rearing_tank",
  BATCH_FIXED_COL
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(histone_metadata)
)

if (length(missing_metadata) > 0) {
  stop(
    "Metadata is missing: ",
    paste(missing_metadata, collapse = ", ")
  )
}

histone_metadata <- histone_metadata %>%
  mutate(
    diet = factor(
      diet,
      levels = c("NC", "HC")
    ),
    day_categ = factor(
      day_categ,
      levels = DAY_LEVELS
    ),
    rearing_tank = factor(rearing_tank),
    hptm_batch = factor(
      .data[[BATCH_FIXED_COL]]
    )
  )

histone_metadata$diet <- droplevels(
  histone_metadata$diet
)

histone_metadata$day_categ <- droplevels(
  histone_metadata$day_categ
)

histone_metadata$hptm_batch <- droplevels(
  histone_metadata$hptm_batch
)
histone_metadata$rearing_tank <- droplevels(
  histone_metadata$rearing_tank
)

cat("\nTank distribution:\n")
print(table(
  histone_metadata$diet,
  histone_metadata$rearing_tank
))


if (anyNA(histone_metadata$rearing_tank) || anyNA(histone_metadata$hptm_batch)) {
  stop("Missing rearing tank or analytical batch in the metadata.")
}

if (any(is.na(histone_metadata$day_categ))) {
  stop("Unexpected values detected in day_categ.")
}

if (nlevels(histone_metadata$diet) != 2) {
  stop("Both NC and HC must be present.")
}

if (nlevels(histone_metadata$hptm_batch) < 2) {
  stop("The liver hPTM batch variable has fewer than two levels.")
}

cat("\nSamples retained:", nrow(histone_metadata), "\n")

cat("\nDiet counts:\n")
print(table(histone_metadata$diet))

cat("\nDiet x day table:\n")
print(
  table(
    histone_metadata$diet,
    histone_metadata$day_categ
  )
)

cat("\nBatch counts:\n")
print(table(histone_metadata$hptm_batch))

histone_features <- colnames(histone_data)

set.seed(42)

results <- list()
models <- list()

for (ptm in histone_features) {
  
  cat("Evaluating:", ptm, "\n")
  
  dat <- histone_metadata
  dat$response <- histone_data[rownames(dat), ptm]
  dat <- droplevels(dat[!is.na(dat$response), ])
  
  # Same conditional formula for all candidate models
  mean_formula <- response ~ day_categ * diet +
    hptm_batch + (1 | rearing_tank)
  
  # Candidate models
  models[[ptm]] <- list(
    
    Gaussian = tryCatch(
      glmmTMB(
        mean_formula,
        data = dat,
        family = gaussian()
      ),
      error = function(e) NULL
    ),
    
    Gaussian_disp = tryCatch(
      glmmTMB(
        mean_formula,
        dispformula = ~ day_categ * diet,
        data = dat,
        family = gaussian()
      ),
      error = function(e) NULL
    ),
    
    Student_t = tryCatch(
      glmmTMB(
        mean_formula,
        data = dat,
        family = t_family()
      ),
      error = function(e) NULL
    ),
    
    Student_t_disp = tryCatch(
      glmmTMB(
        mean_formula,
        dispformula = ~ day_categ * diet,
        data = dat,
        family = t_family()
      ),
      error = function(e) NULL
    )
  )
  
  # Model diagnostics
  for (family in names(models[[ptm]])) {
    
    fit <- models[[ptm]][[family]]
    
    ok <- !is.null(fit) &&
      fit$fit$convergence == 0 &&
      isTRUE(fit$sdr$pdHess)
    
    p_uniformity <- NA_real_
    p_dispersion <- NA_real_
    p_outliers <- NA_real_
    
    if (ok) {
      
      sim <- tryCatch(
        DHARMa::simulateResiduals(
          fit,
          n = 1000,
          refit = FALSE,
          plot = FALSE
        ),
        error = function(e) NULL
      )
      
      if (!is.null(sim)) {
        
        p_uniformity <- tryCatch(
          DHARMa::testUniformity(sim, plot = FALSE)$p.value,
          error = function(e) NA_real_
        )
        
        p_dispersion <- tryCatch(
          DHARMa::testDispersion(sim, plot = FALSE)$p.value,
          error = function(e) NA_real_
        )
        
        p_outliers <- tryCatch(
          DHARMa::testOutliers(sim, plot = FALSE)$p.value,
          error = function(e) NA_real_
        )
      }
    }
    
    results[[length(results) + 1]] <- data.frame(
      PTM = ptm,
      Model = family,
      Converged = ok,
      AIC = if (ok) AIC(fit) else NA_real_,
      Uniformity_p = p_uniformity,
      Dispersion_p = p_dispersion,
      Outlier_p = p_outliers
    )
  }
}

# MODEL COMPARISON AND SELECTION
comparison <- bind_rows(results) %>%
  group_by(Model) %>%
  mutate(
    Uniformity_FDR = p.adjust(Uniformity_p, method = "BH"),
    Dispersion_FDR = p.adjust(Dispersion_p, method = "BH"),
    Outlier_FDR = p.adjust(Outlier_p, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    Adequate = Converged &
      !is.na(Uniformity_FDR) &
      !is.na(Dispersion_FDR) &
      !is.na(Outlier_FDR) &
      Uniformity_FDR >= 0.05 &
      Dispersion_FDR >= 0.05 &
      Outlier_FDR >= 0.05
  )

# Select lowest-AIC adequate model for each PTM
selection <- comparison %>%
  group_by(PTM) %>%
  summarise(
    Selected = {
      valid <- which(Adequate & is.finite(AIC))
      
      if (length(valid) == 0) {
        "Review"
      } else {
        Model[valid[which.min(AIC[valid])]]
      }
    },
    .groups = "drop"
  )

print(selection, n = Inf)
print(table(selection$Selected))

# Save candidate models and selection
saveRDS(
  models,
  file.path(fits_dir, "all_candidate_models.rds")
)

readr::write_csv(
  selection,
  file.path(summary_dir, "model_selection.csv")
)

readr::write_csv(
  comparison,
  file.path(summary_dir, "model_comparison.csv")
)

# Wide comparison table
comparison_table <- comparison %>%
  select(
    PTM, Model, Converged, AIC,
    Uniformity_p, Dispersion_p, Outlier_p,
    Uniformity_FDR, Dispersion_FDR, Outlier_FDR,
    Adequate
  ) %>%
  pivot_wider(
    names_from = Model,
    values_from = c(
      Converged, AIC,
      Uniformity_p, Dispersion_p, Outlier_p,
      Uniformity_FDR, Dispersion_FDR, Outlier_FDR,
      Adequate
    ),
    names_glue = "{.value}_{Model}"
  ) %>%
  left_join(selection, by = "PTM")

print(comparison_table, n = Inf, width = Inf)

readr::write_csv(
  comparison_table,
  file.path(
    summary_dir,
    "Gaussian_vs_Student_t_comparison.csv"
  )
)



# liver hPTMs — FINAL ANALYSIS USING SELECTED MODELS
stopifnot(
  nrow(selection) == ncol(histone_data),
  setequal(selection$PTM, colnames(histone_data)),
  all(selection$Selected %in% c(
    "Gaussian",
    "Gaussian_disp",
    "Student_t",
    "Student_t_disp"
  ))
)

# EXTRACT SELECTED MODELS
selected_models <- setNames(
  lapply(seq_len(nrow(selection)), function(i) {
    
    ptm <- selection$PTM[i]
    family <- selection$Selected[i]
    
    fit <- models[[ptm]][[family]]
    
    stopifnot(
      !is.null(fit),
      fit$fit$convergence == 0,
      isTRUE(fit$sdr$pdHess)
    )
    
    fit
    
  }),
  selection$PTM
)

saveRDS(
  selected_models,
  file.path(fits_dir, "all_selected_models.rds")
)

# HC - NC CONTRASTS AND DHARMa DIAGNOSTICS
emmeans_results <- list()
contrast_results <- list()
diagnostic_results <- list()

for (ptm in names(selected_models)) {
  
  cat("\nProcessing:", ptm, "\n")
  
  fit <- selected_models[[ptm]]
  
  family <- selection$Selected[
    match(ptm, selection$PTM)
  ]
  ptm_safe <- gsub("[^[:alnum:]_.-]", "_", ptm)
  
  
  # Save selected model and summary
  writeLines(
    capture.output(summary(fit)),
    file.path(fits_dir, paste0(ptm_safe, "_model_summary.txt"))
  )
  # DHARMa
  sim <- DHARMa::simulateResiduals(
    fittedModel = fit,
    n = 1000,
    plot = FALSE
  )
  
  diagnostic_results[[ptm]] <- tibble(
    PTM = ptm,
    Model = family,
    N = nobs(fit),
    Convergence = fit$fit$convergence,
    pdHess = fit$sdr$pdHess,
    AIC = AIC(fit),
    Uniformity_p = DHARMa::testUniformity(sim)$p.value,
    Dispersion_p = DHARMa::testDispersion(sim)$p.value,
    Outlier_p = DHARMa::testOutliers(sim)$p.value
  )
  
  pdf(
    file.path(
      diagnostic_dir,
      paste0(ptm_safe, "_", family, "_DHARMa.pdf")
    ),
    width = 9,
    height = 6
  )
  
  plot(sim, quantreg = FALSE)
  
  dev.off()
  
  # Estimated marginal means
  emm <- emmeans::emmeans(
    fit,
    ~ diet | day_categ
  )
  
  emmeans_results[[ptm]] <- as.data.frame(
    summary(
      emm,
      infer = c(TRUE, FALSE),
      level = 0.95
    )
  ) %>%
    mutate(
      feature = ptm,
      Model = family
    ) %>%
    relocate(feature, Model)
  
  
  # HC - NC contrasts
  contrast_object <- emmeans::contrast(
    emm,
    method = list("HC - NC" = c(-1, 1)),
    adjust = "none"
  )
  
  contrast_results[[ptm]] <- as.data.frame(
    summary(
      contrast_object,
      infer = c(TRUE, TRUE),
      level = 0.95,
      adjust = "none"
    )
  ) %>%
    mutate(
      feature = ptm,
      Model = family
    ) %>%
    relocate(feature, Model)
}


# EXPORT DIAGNOSTICS
diagnostic_df <- bind_rows(diagnostic_results) %>%
  mutate(
    Uniformity_FDR = p.adjust(Uniformity_p, "BH"),
    Dispersion_FDR = p.adjust(Dispersion_p, "BH"),
    Outlier_FDR = p.adjust(Outlier_p, "BH"),
    Any_flag = (
      Uniformity_FDR < 0.05 |
        Dispersion_FDR < 0.05 |
        Outlier_FDR < 0.05
    )
  )

print(diagnostic_df, n = Inf)

cat(
  "\nSelected models with significant diagnostic deviations:",
  sum(diagnostic_df$Any_flag),
  "/",
  nrow(diagnostic_df),
  "\n"
)

readr::write_csv(
  diagnostic_df,
  file.path(
    summary_dir,
    "selected_model_DHARMa_diagnostics.csv"
  )
)


# COMBINE EMMEANS
emmeans_df <- bind_rows(emmeans_results)
readr::write_csv(
  emmeans_df,
  file.path(
    summary_dir,
    "all_features_selected_emmeans_diet_by_day.csv"
  )
)
# COMBINE HC - NC CONTRASTS
contrast_df <- bind_rows(contrast_results)
# Standardize confidence intervals across Gaussian / Student-t results.
for (nm in c("lower.CL", "asymp.LCL", "upper.CL", "asymp.UCL",
             "t.ratio", "z.ratio")) {
  if (!nm %in% names(contrast_df)) contrast_df[[nm]] <- NA_real_
}
contrast_df$lower_95 <- dplyr::coalesce(
  contrast_df$lower.CL, contrast_df$asymp.LCL
)
contrast_df$upper_95 <- dplyr::coalesce(
  contrast_df$upper.CL, contrast_df$asymp.UCL
)
contrast_df$statistic <- dplyr::coalesce(
  contrast_df$t.ratio, contrast_df$z.ratio
)

contrast_df <- contrast_df %>%
  mutate(
    p_value = p.value
  ) %>%
  select(
    feature,
    Model,
    day_categ,
    contrast,
    estimate,
    SE,
    lower_95,
    upper_95,
    statistic,
    p_value
  ) %>%
  group_by(day_categ) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    direction = if_else(
      estimate >= 0,
      "HC > NC",
      "HC < NC"
    ),
    abs_est = abs(estimate)
  )

readr::write_csv(
  contrast_df,
  file.path(
    summary_dir,
    "all_features_selected_HC_minus_NC_by_day.csv"
  )
)

cat(
  "\nTotal HC - NC contrasts:",
  nrow(contrast_df),
  "\n"
)
