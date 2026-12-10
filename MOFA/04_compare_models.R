suppressPackageStartupMessages({
  library(MOFA2)
  library(ggplot2)
})

# Input / output
model_dir  <- "mofa_models"
output_dir <- "elbo_mofa_models"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# Load models

model_files <- sort(list.files(
  model_dir,
  pattern = "\\.hdf5$",
  full.names = TRUE
))

if (length(model_files) < 2) {
  stop("At least two .hdf5 models are required in: ", model_dir)
}

models <- lapply(model_files, MOFA2::load_model)
names(models) <- tools::file_path_sans_ext(basename(model_files))


# Raw ELBO table

elbo_data <- data.frame(
  model = names(models),
  raw_ELBO = vapply(models, MOFA2::get_elbo, numeric(1)),
  stringsAsFactors = FALSE
)

# Extract seed 
elbo_data$seed <- as.integer(
  sub(".*_rs([0-9]+)$", "\\1", elbo_data$model)
)

if (anyNA(elbo_data$seed)) {
  stop(
    "Could not extract seeds from model names. ",
    "Expected names such as: K25_rs"
  )
}

elbo_data <- elbo_data[order(elbo_data$seed), ]
elbo_data$model <- factor(elbo_data$model, levels = elbo_data$model)

best_row <- which.max(elbo_data$raw_ELBO)
best_model <- as.character(elbo_data$model[best_row])

write.csv(
  elbo_data,
  file.path(output_dir, "ELBO_comparison_data.csv"),
  row.names = FALSE
)

writeLines(
  c(
    paste("Best model:", best_model),
    paste(
      "Raw ELBO:",
      format(elbo_data$raw_ELBO[best_row], big.mark = ",")
    ),
    "Selection criterion: highest raw ELBO."
  ),
  file.path(output_dir, "best_model.txt")
)

# ELBO plot
elbo_range <- range(elbo_data$raw_ELBO)
elbo_pad <- max(diff(elbo_range) * 0.10, 1)


# ELBO bar plot — custom baseline
elbo_min <- min(elbo_data$raw_ELBO)
elbo_max <- max(elbo_data$raw_ELBO)

# Baseline slightly below the lowest ELBO
baseline <- elbo_min - 0.10 * (elbo_max - elbo_min)

# Transform values for plotting
elbo_data$ELBO_plot <- elbo_data$raw_ELBO - baseline

p_elbo <- ggplot(
  elbo_data,
  aes(x = model, y = ELBO_plot)
) +
  geom_col(
    aes(fill = model == best_model),
    width = 0.75,
    color = "black",
    linewidth = 0.3
  ) +
  scale_fill_manual(
    values = c("FALSE" = "grey70", "TRUE" = "#D73027"),
    guide = "none"
  ) +
  scale_y_continuous(
    labels = function(x) {
      scales::comma(x + baseline)
    },
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = "MOFA model / random seed",
    y = "Final raw ELBO (higher is better)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    )
  )

print(p_elbo)
ggsave(
  file.path(output_dir, "ELBO_raw_by_seed.pdf"),
  p_elbo,
  width = 7,
  height = 4
)

ggsave(
  file.path(output_dir, "ELBO_raw_by_seed.tiff"),
  p_elbo,
  width = 7,
  height = 4,
  dpi = 1200,
  compression = "lzw"
)

# Factor reproducibility heatmap
factor_heatmap <- MOFA2::compare_factors(
  models,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize = 10,
  show_rownames = FALSE,
  show_colnames = FALSE,
  silent = TRUE
)

save_factor_heatmap <- function(filename, type = c("pdf", "tiff")) {
  
  type <- match.arg(type)
  
  if (type == "pdf") {
    grDevices::pdf(
      filename,
      width = 8,
      height = 8,
      useDingbats = FALSE
    )
  } else {
    grDevices::tiff(
      filename,
      width = 8,
      height = 8,
      units = "in",
      res = 1200,
      compression = "lzw"
    )
  }
  
  grid::grid.newpage()
  grid::grid.draw(factor_heatmap$gtable)
  grDevices::dev.off()
}

save_factor_heatmap(
  file.path(output_dir, "factor_comparison.pdf"),
  type = "pdf"
)

save_factor_heatmap(
  file.path(output_dir, "factor_comparison.tiff"),
  type = "tiff"
)



writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)


