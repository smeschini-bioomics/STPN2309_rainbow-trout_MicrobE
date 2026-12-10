library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)
library(readr)

set.seed(2026)

input_files <- list(
  midgut = "input_files/H3_H4_midgut_batch_corrected_limma.rds",
  liver  = "input_files/H3_H4_liver_batch_corrected_limma.rds"
)

n_boot <- 1000

diet_colors <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)

dir.create(
  "results/PTM_bootstrap_trajectories",
  recursive = TRUE,
  showWarnings = FALSE
)


# Load metadata
meta_obj <- readRDS("metadata_for_omics_data.rds")
meta <- meta_obj$metadata

# Sample IDs are stored as row names
meta <- meta %>%
  rownames_to_column("sample_id") %>%
  mutate(
    sample_id = as.character(sample_id),
    diet = as.character(diet),
    day = as.numeric(
      sub("^day_", "", as.character(day_categ))
    )
  ) %>%
  filter(
    diet %in% c("NC", "HC"),
    day %in% c(1, 2, 3, 4, 10, 15, 22)
  ) %>%
  select(sample_id, diet, day)


# Bootstrap function
bootstrap_ptms <- function(mat, metadata, n_boot = 1000) {
  stopifnot(
    !is.null(rownames(mat)),
    !is.null(colnames(mat))
  )
  
  common <- intersect(rownames(mat), metadata$sample_id)
  
  if (length(common) == 0) {
    stop("No matching sample IDs")
  }
  
  metadata <- metadata %>%
    filter(sample_id %in% common) %>%
    arrange(match(sample_id, rownames(mat)))
  
  mat <- mat[metadata$sample_id, , drop = FALSE]
  
  groups <- split(
    seq_len(nrow(metadata)),
    interaction(metadata$diet, metadata$day, drop = TRUE)
  )
  
  results <- vector("list", length(groups) * n_boot)
  
  k <- 1L
  
  for (group in groups) {
    
    group_meta <- metadata[group, , drop = FALSE]
    
    for (b in seq_len(n_boot)) {
      
      sampled <- sample(
        group,
        size = length(group),
        replace = TRUE
      )
      
      boot_mean <- colMeans(
        mat[sampled, , drop = FALSE],
        na.rm = TRUE
      )
      
      results[[k]] <- tibble(
        bootstrap = b,
        diet = group_meta$diet[1],
        day = group_meta$day[1],
        PTM = colnames(mat),
        abundance = as.numeric(boot_mean)
      )
      
      k <- k + 1L
    }
  }
  
  bind_rows(results)
}


# Plot each PTM
plot_ptm <- function(df, ptm_name, tissue) {
  
  plot_data <- df %>%
    filter(PTM == ptm_name) %>%
    arrange(diet, bootstrap, day)
  
  # Original bootstrap mean at each day
  mean_data <- plot_data %>%
    group_by(diet, day) %>%
    summarise(
      abundance = mean(abundance, na.rm = TRUE),
      .groups = "drop"
    )
  
  ggplot(
    plot_data,
    aes(x = day, y = abundance)
  ) +
    
    geom_line(
      aes(
        group = interaction(diet, bootstrap),
        color = diet
      ),
      alpha = 0.035,
      linewidth = 0.25
    ) +
    
    geom_smooth(
      data = mean_data,
      aes(color = diet, group = diet),
      method = "loess",
      formula = y ~ x,
      span = 0.75,
      se = FALSE,
      linewidth = 1.3
    ) +
    
    scale_color_manual(values = diet_colors) +
    
    scale_x_continuous(
      breaks = days
    ) +
    
    labs(
      title = paste(tissue, "—", ptm_name),
      x = "Sampling day",
      y = "Batch-corrected PTM abundance",
      color = "Diet"
    ) +
    
    theme_classic(base_size = 13) +
    
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "top"
    )
}


# Run separately for both tissues
for (tissue in names(input_files)) {
  
  message("Processing ", tissue)
  
  obj <- readRDS(input_files[[tissue]])
  
  matrix_name <- "ptm_batch_corrected_limma"
  
  if (!matrix_name %in% names(obj)) {
    stop(
      "Matrix not found in ", tissue,
      ". Available components: ",
      paste(names(obj), collapse = ", ")
    )
  }
  
  mat <- as.matrix(obj[[matrix_name]])
  
  storage.mode(mat) <- "numeric"
  
  boot_results <- bootstrap_ptms(
    mat = mat,
    metadata = meta,
    n_boot = n_boot
  )
  
  output_dir <- file.path(
    "results/PTM_bootstrap_trajectories",
    tissue
  )
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  saveRDS(
    boot_results,
    file.path(output_dir, "bootstrap_results_1000.rds")
  )
  
  for (ptm in unique(boot_results$PTM)) {
    
    p <- plot_ptm(
      boot_results,
      ptm_name = ptm,
      tissue = tissue
    )
    
    safe_name <- gsub(
      "[^A-Za-z0-9_-]",
      "_",
      ptm
    )
    
    ggsave(
      filename = file.path(
        output_dir,
        paste0(safe_name, "_bootstrap_trajectories.pdf")
      ),
      plot = p,
      width = 8,
      height = 5.5
    )
  }
}
