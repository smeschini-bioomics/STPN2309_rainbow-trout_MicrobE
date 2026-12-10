# libraries
suppressPackageStartupMessages({
  library(microeco)
  library(mixOmics)
  library(PLSDAbatch)
  library(vegan)
  library(ggplot2)
  library(gridExtra)
  library(grid)
})

# select the dataset
input_file <- file.path("Rdata", "16s_dataset.RData")

# set the output directory
output_dir <- "04_PLSDAbatch_exploration"

# check
stopifnot(file.exists(input_file))

dir.create(file.path(output_dir, "Digesta"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "Mucus"), recursive = TRUE, showWarnings = FALSE)


# Load data and retain Digesta/Mucus samples from NC and HC fish
load(input_file)

if (!exists("mt_raw")) {
  stop("Object 'mt_raw' was not found in: ", input_file)
}

# PLSDAbatch expects samples in rows and ASVs in columns.
otu_mat <- t(as.matrix(mt_raw$otu_table))
storage.mode(otu_mat) <- "numeric"

meta <- as.data.frame(mt_raw$sample_table)
meta <- meta[rownames(otu_mat), , drop = FALSE]

stopifnot(identical(rownames(meta), rownames(otu_mat)))

keep_samples <- meta$sample_type %in% c("Digesta", "Mucus") &
  meta$Diet %in% c("NC", "HC")

meta <- meta[keep_samples, , drop = FALSE]
otu_mat <- otu_mat[rownames(meta), , drop = FALSE]

meta$Diet <- factor(meta$Diet, levels = c("NC", "HC"))

stopifnot(identical(rownames(meta), rownames(otu_mat)))

# Remove unused factor levels after filtering
meta$sample_type <- droplevels(meta$sample_type)
meta$Diet <- droplevels(factor(meta$Diet, levels = c("NC", "HC")))

# Confirm that only the intended samples remain
stopifnot(all(as.character(meta$sample_type) %in% c("Digesta", "Mucus")))
stopifnot(all(as.character(meta$Diet) %in% c("NC", "HC")))

# Print sample numbers within each compartment
cat("\nSamples retained by compartment and diet:\n")

sample_counts <- as.data.frame.matrix(
  table(meta$sample_type, meta$Diet)
)

sample_counts$Total <- rowSums(sample_counts)
print(sample_counts)

# Define biological, rearing-tank and technical variables

day_var <- "Day"

if (!day_var %in% names(meta)) {
  stop(
    "Column '", day_var, "' was not found. Available metadata columns are:\n",
    paste(names(meta), collapse = ", ")
  )
}


# Rearing tank

tank_var <- "rearing_tank"

if (!tank_var %in% names(meta)) {
  stop(
    "Column '", tank_var, "' was not found. Available metadata columns are:\n",
    paste(names(meta), collapse = ", ")
  )
}

meta[[tank_var]] <- factor(
  trimws(as.character(meta[[tank_var]]))
)

cat("\nRearing tank × Diet:\n")
print(table(meta[[tank_var]], meta$Diet))

# Confirm that each tank belongs to only one diet
n_diets_per_tank <- tapply(
  as.character(meta$Diet),
  meta[[tank_var]],
  function(x) length(unique(x))
)

if (!all(n_diets_per_tank == 1L)) {
  stop(
    "At least one rearing tank is associated with more than one diet. ",
    "Check the metadata."
  )
}

cat("\nConfirmed: rearing tank is nested within Diet.\n")

# Technical variables
batch_vars <- c(
  "DNA_extraction_batch",
  "grinding_method",
  "PCR1_batch",
  "PGTB_batch"
)

batch_labels <- c(
  DNA_extraction_batch = "DNA extraction date",
  grinding_method = "Mechanical lysis device",
  PCR1_batch = "PCR1 batch",
  PGTB_batch = "Illumina sequencing plate"
)

clean_batch_cols <- function(df, variables) {
  
  missing_vars <- setdiff(variables, names(df))
  
  if (length(missing_vars) > 0L) {
    stop("Missing technical variables: ", paste(missing_vars, collapse = ", "))
  }
  
  for (variable in variables) {
    df[[variable]] <- factor(trimws(as.character(df[[variable]])))
  }
  
  df
}

# Split compartments

meta_digesta <- meta[meta$sample_type == "Digesta", , drop = FALSE]
meta_mucus <- meta[meta$sample_type == "Mucus", , drop = FALSE]

otu_digesta <- otu_mat[rownames(meta_digesta), , drop = FALSE]
otu_mucus <- otu_mat[rownames(meta_mucus), , drop = FALSE]

meta_digesta <- clean_batch_cols(meta_digesta, batch_vars)
meta_mucus <- clean_batch_cols(meta_mucus, batch_vars)



# Pre-filter raw ASV counts and CLR-transform each compartment
pf_digesta <- PreFL(data = otu_digesta, keep.spl = 10, keep.var = 0.001)
pf_mucus <- PreFL(data = otu_mucus, keep.spl = 10, keep.var = 0.001)

cat(
  "\nDigesta ASVs: ", ncol(otu_digesta), " before filtering; ",
  ncol(pf_digesta$data.filter), " after filtering.\n",
  sep = ""
)

cat(
  "Mucus ASVs: ", ncol(otu_mucus), " before filtering; ",
  ncol(pf_mucus$data.filter), " after filtering.\n",
  sep = ""
)

X_digesta <- logratio.transfo(
  X = pf_digesta$data.filter,
  logratio = "CLR",
  offset = 1
)

X_mucus <- logratio.transfo(
  X = pf_mucus$data.filter,
  logratio = "CLR",
  offset = 1
)

class(X_digesta) <- "matrix"
class(X_mucus) <- "matrix"

# Plotting helpers

draw_panel <- function(grobs, ncol = 2, top = NULL) {
  
  panel <- gridExtra::arrangeGrob(
    grobs = grobs,
    ncol = ncol,
    top = top
  )
  
  grid::grid.newpage()
  grid::grid.draw(panel)
  
  invisible(panel)
}


get_top_pc1_asv <- function(pca_object) {
  
  top_asv <- unlist(
    mixOmics::selectVar(pca_object, comp = 1)$name,
    use.names = FALSE
  )[1]
  
  if (
    length(top_asv) == 0L ||
    is.na(top_asv) ||
    !top_asv %in% rownames(pca_object$loadings$X)
  ) {
    top_asv <- names(
      sort(abs(pca_object$loadings$X[, 1]), decreasing = TRUE)
    )[1]
  }
  
  top_asv
}



# One compact QC workflow per compartment

run_compartment_batch_qc <- function(
    X,
    meta_df,
    compartment,
    outdir,
    day_var,
    tank_var,
    batch_vars,
    batch_labels
) {
  
  stopifnot(identical(rownames(X), rownames(meta_df)))
  
  # PCA
  pca_before <- mixOmics::pca(X, ncomp = 3, scale = TRUE)
  top_asv <- get_top_pc1_asv(pca_before)
  
  # Rearing-tank PCA exploration
  
  tank_pca_panels <- list()
  
  # All samples
  tank_all <- droplevels(
    factor(trimws(as.character(meta_df[[tank_var]])))
  )
  names(tank_all) <- rownames(meta_df)
  
  tank_pca_panels[["All"]] <- Scatter_Density(
    object = pca_before,
    batch = tank_all,
    trt = NULL,
    title = "Rearing tank - all samples"
  )
  
  
  # NC only
  keep_nc <- meta_df$Diet == "NC"
  
  X_nc <- X[keep_nc, , drop = FALSE]
  meta_nc <- meta_df[keep_nc, , drop = FALSE]
  
  pca_nc <- mixOmics::pca(X_nc, ncomp = 3, scale = TRUE)
  
  tank_nc <- droplevels(
    factor(trimws(as.character(meta_nc[[tank_var]])))
  )
  names(tank_nc) <- rownames(meta_nc)
  
  tank_pca_panels[["NC"]] <- Scatter_Density(
    object = pca_nc,
    batch = tank_nc,
    trt = NULL,
    title = "Rearing tank - NC"
  )
  
  
  # HC only
  keep_hc <- meta_df$Diet == "HC"
  
  X_hc <- X[keep_hc, , drop = FALSE]
  meta_hc <- meta_df[keep_hc, , drop = FALSE]
  
  pca_hc <- mixOmics::pca(X_hc, ncomp = 3, scale = TRUE)
  
  tank_hc <- droplevels(
    factor(trimws(as.character(meta_hc[[tank_var]])))
  )
  names(tank_hc) <- rownames(meta_hc)
  
  tank_pca_panels[["HC"]] <- Scatter_Density(
    object = pca_hc,
    batch = tank_hc,
    trt = NULL,
    title = "Rearing tank - HC"
  )
  
  # technical batch analysis
  
  pca_density_panels <- list()
  boxplots <- list()
  densityplots <- list()
  pRDA_plot_rows <- list()
  
  report_lines <- c(
    paste0("Compartment: ", compartment),
    paste0("Top PC1 ASV: ", top_asv),
    "Biological covariate in technical-batch models and pRDA:",
    "Diet-by-Day grouping factor (Diet × Day).",
    "",
    strrep("=", 78)
  )
  
  
  for (batch_var in batch_vars) {
    
    batch_label <- batch_labels[[batch_var]]
    batch_values <- trimws(as.character(meta_df[[batch_var]]))
    
    keep_batch <- !is.na(batch_values) & nzchar(batch_values)
    
    X_batch <- X[keep_batch, , drop = FALSE]
    meta_batch <- meta_df[keep_batch, , drop = FALSE]
    batch <- droplevels(factor(batch_values[keep_batch]))
    
    if (nlevels(batch) < 2L) {
      warning(
        compartment, " - ", batch_label,
        ": fewer than two levels; analysis skipped."
      )
      next
    }
    
    diet_batch <- droplevels(
      factor(meta_batch$Diet, levels = c("NC", "HC"))
    )
    
    day_batch <- droplevels(
      factor(meta_batch[[day_var]])
    )
    
    trt_model <- droplevels(
      interaction(diet_batch, day_batch, sep = "_", drop = TRUE)
    )
    
    names(batch) <- rownames(meta_batch)
    
    if (all(keep_batch)) {
      pca_for_panel <- pca_before
    } else {
      pca_for_panel <- mixOmics::pca(
        X_batch,
        ncomp = 3,
        scale = TRUE
      )
    }
    
    pca_density_panels[[batch_var]] <- Scatter_Density(
      object = pca_for_panel,
      batch = batch,
      trt = NULL,
      title = batch_label
    )
    
    
    # Top selected-ASV boxplot and density plot
    top_asv_df <- data.frame(
      value = as.numeric(X_batch[, top_asv]),
      batch = batch
    )
    
    boxplots[[batch_var]] <- box_plot(
      df = top_asv_df,
      title = batch_label,
      x.angle = 30
    )
    
    densityplots[[batch_var]] <- density_plot(
      df = top_asv_df,
      title = batch_label
    )
    
    
    # Linear regression for selected ASV
    batch_sizes <- table(batch)
    reference_batch <- names(batch_sizes)[which.max(batch_sizes)]
    batch_relevel <- stats::relevel(batch, ref = reference_batch)
    
    top_lm <- linear_regres(
      data = X_batch[, top_asv],
      trt = trt_model,
      batch.fix = batch_relevel,
      type = "linear model"
    )
    
    lm_fit <- top_lm$model$data
    lm_summary <- summary(lm_fit)
    
    batch_global_test <- drop1(lm_fit, test = "F")
    batch_global_test <- batch_global_test[
      rownames(batch_global_test) == "batch.fix",
      ,
      drop = FALSE
    ]
    
    
    # pRDA / variation partitioning for technical factor
    factors_df <- data.frame(
      trt = trt_model,
      batch = batch,
      row.names = rownames(X_batch)
    )
    
    rda_before <- vegan::varpart(
      X_batch,
      ~ trt,
      ~ batch,
      data = factors_df,
      scale = TRUE
    )
    
    indfract <- rda_before$part$indfract
    
    prop_raw <- data.frame(
      Treatment = indfract[1, "Adj.R.squared"],
      Intersection = indfract[3, "Adj.R.squared"],
      Batch = indfract[2, "Adj.R.squared"],
      Residuals = indfract[4, "Adj.R.squared"]
    )
    
    rownames(prop_raw) <- batch_label
    
    # Plot transformation only
    prop_plot <- prop_raw
    prop_plot[prop_plot < 0] <- 0
    prop_plot <- prop_plot / sum(unlist(prop_plot))
    
    pRDA_plot_rows[[batch_var]] <- prop_plot
    
    
    # Report
    report_lines <- c(
      report_lines,
      "",
      paste0("Technical factor: ", batch_label),
      paste0("Selected ASV: ", top_asv),
      paste0("Reference batch: ", reference_batch),
      "Samples per batch:",
      capture.output(table(batch)),
      "",
      "Linear model: CLR abundance ~ Diet-by-Day group + technical batch",
      capture.output(lm_summary),
      "",
      "Global batch test: partial F-test adjusted for Diet × Day",
      capture.output(batch_global_test),
      "",
      "Raw pRDA adjusted R² fractions:",
      capture.output(prop_raw),
      strrep("-", 78)
    )
  }
  
  tank_prop_raw_list <- list()
  tank_prop_plot_list <- list()
  
  for (diet_level in c("NC", "HC")) {
    
    keep_diet <- meta_df$Diet == diet_level &
      !is.na(meta_df[[tank_var]]) &
      nzchar(trimws(as.character(meta_df[[tank_var]]))) &
      !is.na(meta_df[[day_var]]) &
      nzchar(trimws(as.character(meta_df[[day_var]])))
    
    X_diet <- X[keep_diet, , drop = FALSE]
    meta_diet <- meta_df[keep_diet, , drop = FALSE]
    
    day_diet <- droplevels(
      factor(meta_diet[[day_var]])
    )
    
    tank_diet <- droplevels(
      factor(trimws(as.character(meta_diet[[tank_var]])))
    )
    
    if (nlevels(day_diet) < 2L) {
      warning(
        compartment, " - ", diet_level,
        ": fewer than two sampling days; tank analysis skipped."
      )
      next
    }
    
    if (nlevels(tank_diet) < 2L) {
      warning(
        compartment, " - ", diet_level,
        ": fewer than two rearing tanks; tank analysis skipped."
      )
      next
    }
    
    factors_diet <- data.frame(
      Day = day_diet,
      Tank = tank_diet,
      row.names = rownames(X_diet)
    )
    
    tank_varpart <- vegan::varpart(
      X_diet,
      ~ Day,
      ~ Tank,
      data = factors_diet,
      scale = TRUE
    )
    
    tank_indfract <- tank_varpart$part$indfract
    
    tank_prop_raw <- data.frame(
      Day = tank_indfract[1, "Adj.R.squared"],
      Intersection = tank_indfract[3, "Adj.R.squared"],
      Tank = tank_indfract[2, "Adj.R.squared"],
      Residuals = tank_indfract[4, "Adj.R.squared"]
    )
    
    rownames(tank_prop_raw) <- diet_level
    
    tank_prop_raw_list[[diet_level]] <- tank_prop_raw
    
    
    # Plot transformation only:
    # negative adjusted R² fractions are set to zero for visualization.
    tank_prop_plot <- tank_prop_raw
    tank_prop_plot[tank_prop_plot < 0] <- 0
    tank_prop_plot <- tank_prop_plot / sum(unlist(tank_prop_plot))
    
    tank_prop_plot_list[[diet_level]] <- tank_prop_plot
    
    
    # Add raw tank results to report
    report_lines <- c(
      report_lines,
      "",
      strrep("=", 78),
      paste0("REARING-TANK ANALYSIS - ", diet_level),
      "",
      paste0("Diet fixed at: ", diet_level),
      paste0(
        "Rearing tanks: ",
        paste(levels(tank_diet), collapse = ", ")
      ),
      paste0("Number of samples: ", nrow(meta_diet)),
      "",
      "Samples by Day × Tank:",
      capture.output(table(day_diet, tank_diet)),
      "",
      "Variation partitioning: Day versus rearing tank",
      "",
      "Raw adjusted R² fractions:",
      capture.output(tank_prop_raw),
      "",
      "Interpretation:",
      "Day          = unique sampling-day fraction",
      "Intersection = shared Day / Tank fraction",
      "Tank         = unique rearing-tank fraction after accounting for Day",
      "Residuals    = unexplained fraction",
      strrep("=", 78)
    )
  }
  
  
  # Combine NC and HC tank results
  tank_prop_raw_all <- do.call(
    rbind,
    tank_prop_raw_list
  )
  
  tank_prop_plot_all <- do.call(
    rbind,
    tank_prop_plot_list
  )

  # Plot tank variance partitioning
  
  tank_plot_df <- data.frame(
    Diet = rep(
      rownames(tank_prop_plot_all),
      each = ncol(tank_prop_plot_all)
    ),
    Component = factor(
      rep(
        colnames(tank_prop_plot_all),
        times = nrow(tank_prop_plot_all)
      ),
      levels = c("Day", "Intersection", "Tank", "Residuals")
    ),
    Proportion = as.numeric(t(tank_prop_plot_all))
  )
  
  tank_variance_plot <- ggplot(
    tank_plot_df,
    aes(
      x = Diet,
      y = Proportion,
      fill = Component
    )
  ) +
    geom_col(width = 0.7) +
    coord_flip() +
    labs(
      x = NULL,
      y = "Relative variance fraction",
      fill = NULL,
      title = paste0(
        compartment,
        ": rearing-tank variance partitioning within diet"
      )
    ) +
    theme_bw()
  
  diagnostics_pdf <- file.path(
    outdir,
    paste0(compartment, "_batch_diagnostics.pdf")
  )
  
  pdf(diagnostics_pdf, width = 12, height = 8)
  
  # Tank PCA
  draw_panel(
    grobs = tank_pca_panels,
    ncol = 2,
    top = paste0(compartment, ": rearing-tank PCA diagnostics")
  )
  
  # Existing technical-factor PCA
  draw_panel(
    grobs = pca_density_panels,
    ncol = 2,
    top = "PCA with technical-factor density overlays"
  )
  
  draw_panel(
    grobs = boxplots,
    ncol = 2,
    top = paste0("Top PC1 ASV (", top_asv, "): batch-level boxplots")
  )
  
  draw_panel(
    grobs = densityplots,
    ncol = 2,
    top = paste0("Top PC1 ASV (", top_asv, "): batch-level density plots")
  )
  
  dev.off()
  
  draw_panel(
    grobs = tank_pca_panels,
    ncol = 2,
    top = paste0(compartment, ": rearing-tank PCA diagnostics")
  )
  
  draw_panel(
    grobs = pca_density_panels,
    ncol = 2,
    top = NULL
  )
  
  draw_panel(
    grobs = boxplots,
    ncol = 2,
    top = paste0("Top PC1 ASV (", top_asv, ")")
  )
  
  draw_panel(
    grobs = densityplots,
    ncol = 2,
    top = paste0("Top PC1 ASV (", top_asv, ")")
  )
  
  pRDA_summary_plot <- do.call(rbind, pRDA_plot_rows)
  
  rownames(pRDA_summary_plot) <- unname(
    batch_labels[names(pRDA_plot_rows)]
  )
  
  pRDA_plot <- partVar_plot(
    prop.df = pRDA_summary_plot
  )
  
  pRDA_pdf <- file.path(
    outdir,
    paste0(compartment, "_batch_variance_summary.pdf")
  )
  
  print(pRDA_plot)
  
  pdf(pRDA_pdf, width = 8, height = 6)
  print(pRDA_plot)
  dev.off()
  
  tank_variance_pdf <- file.path(
    outdir,
    paste0(compartment, "_rearing_tank_variance_summary.pdf")
  )
  
  print(tank_variance_plot)
  
  pdf(tank_variance_pdf, width = 8, height = 6)
  print(tank_variance_plot)
  dev.off()
  
  report_file <- file.path(
    outdir,
    paste0(compartment, "_batch_QC_statistics.txt")
  )
  
  writeLines(report_lines, report_file)
  
  
  invisible(list(
    pca = pca_before,
    top_asv = top_asv,
    pRDA_relative = pRDA_summary_plot,
    tank_pca = tank_pca_panels,
    tank_varpart_raw = tank_prop_raw_all,
    tank_variance_plot = tank_variance_plot
  ))
}



# Run for Digesta and Mucus

results_digesta <- run_compartment_batch_qc(
  X = X_digesta,
  meta_df = meta_digesta,
  compartment = "Digesta",
  outdir = file.path(output_dir, "Digesta"),
  day_var = day_var,
  tank_var = tank_var,
  batch_vars = batch_vars,
  batch_labels = batch_labels
)

results_mucus <- run_compartment_batch_qc(
  X = X_mucus,
  meta_df = meta_mucus,
  compartment = "Mucus",
  outdir = file.path(output_dir, "Mucus"),
  day_var = day_var,
  tank_var = tank_var,
  batch_vars = batch_vars,
  batch_labels = batch_labels
)


writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)