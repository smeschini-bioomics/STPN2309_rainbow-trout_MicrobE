
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)

# SETTINGS
input_files <- list(
  midgut = "input_files/H3_H4_midgut_batch_corrected_limma.rds",
  liver  = "input_files/H3_H4_liver_batch_corrected_limma.rds"
)

bootstrap_root <- "hPTMs_bootstrap/PTM_bootstrap_trajectories"
output_root <- file.path(bootstrap_root, "all_PTMs_LOESS")

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

days <- c(1, 2, 3, 4, 10, 15, 22)

diet_colors <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)

n_columns <- 5

# METADATA
meta <- readRDS("metadata_for_omics_data.rds")$metadata %>%
  rownames_to_column("sample_id") %>%
  mutate(
    diet = as.character(diet),
    day = as.numeric(sub("^day_", "", as.character(day_categ)))
  ) %>%
  filter(diet %in% c("NC", "HC"), day %in% days) %>%
  select(sample_id, diet, day)

# RUN FOR EACH TISSUE

for (tissue in names(input_files)) {
  # Original PTM matrix
  mat <- readRDS(input_files[[tissue]])$ptm_batch_corrected_limma
  
  ptm_order <- colnames(mat)
  
  stopifnot(
    !anyDuplicated(meta$sample_id),
    all(rownames(mat) %in% meta$sample_id)
  )

  # Original observed means
  original_data <- as.data.frame(mat) %>%
    rownames_to_column("sample_id") %>%
    inner_join(meta, by = "sample_id") %>%
    pivot_longer(
      cols = -c(sample_id, diet, day),
      names_to = "PTM",
      values_to = "abundance"
    ) %>%
    group_by(PTM, diet, day) %>%
    summarise(
      abundance = mean(abundance, na.rm = TRUE),
      .groups = "drop"
    )

  # Existing bootstrap results
  boot_data <- readRDS(
    file.path(
      bootstrap_root,
      tissue,
      "bootstrap_results_1000.rds"
    )
  ) %>%
    mutate(
      PTM = as.character(PTM),
      diet = as.character(diet),
      day = as.numeric(as.character(day))
    )

  # 95% bootstrap percentile confidence intervals
  ci_data <- boot_data %>%
    group_by(PTM, diet, day) %>%
    summarise(
      lower = quantile(abundance, 0.025, na.rm = TRUE),
      upper = quantile(abundance, 0.975, na.rm = TRUE),
      .groups = "drop"
    )
  # Combine observed means and confidence intervals
  plot_data <- original_data %>%
    left_join(ci_data, by = c("PTM", "diet", "day")) %>%
    mutate(
      PTM = factor(PTM, levels = ptm_order),
      diet = factor(diet, levels = c("NC", "HC")),
      day_pos = match(day, days)
    )
  
  message(tissue, ": ", length(ptm_order), " PTMs")
  
  if (anyNA(plot_data$lower) || anyNA(plot_data$upper)) {
    warning("Missing bootstrap confidence intervals in ", tissue)
  }
  # PLOT
  pd <- position_dodge(width = 0.25)
  
  p <- ggplot(
    plot_data,
    aes(
      x = day_pos,
      y = abundance,
      color = diet,
      group = diet
    )
  ) +
    # LOESS fitted to observed means
    geom_smooth(
      method = "loess",
      formula = y ~ x,
      span = 0.75,
      se = FALSE,
      linewidth = 0.9
    ) +
    # 95% bootstrap confidence intervals
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      position = pd,
      width = 0.20,
      linewidth = 0.55
    ) +
    
    # Original observed means
    geom_point(
      position = pd,
      size = 1.8
    ) +
    
    facet_wrap(
      ~ PTM,
      scales = "free_y",
      ncol = n_columns
    ) +
    
    scale_color_manual(
      values = diet_colors,
      breaks = c("NC", "HC")
    ) +
    
    scale_x_continuous(
      breaks = seq_along(days),
      labels = days
    ) +
    
    labs(
      x = "Sampling day",
      y = "Batch-corrected PTM abundance",
      color = "Diet"
    ) +
    
    theme_classic(base_size = 13) +
    
    theme(
      strip.text = element_text(
        size = 11,
        face = "bold"
      ),
      
      strip.background = element_blank(),
      
      axis.text.x = element_text(
        size = 14,
        color = "black"
      ),
      
      axis.text.y = element_text(size = 11),
      axis.title = element_text(size = 15),
      
      legend.position = "top",
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 14),
      
      panel.spacing = grid::unit(1, "lines")
    )
  
  
  # EXPORT
  filename <- paste0(tissue, "_all_PTMs_LOESS")
  
  plot_width <- 14
  
  plot_height <- ceiling(length(ptm_order) / n_columns) * 2 + 1
  
  # PDF
  ggsave(
    file.path(output_root, paste0(filename, ".pdf")),
    plot = p,
    width = plot_width,
    height = plot_height
  )
  
  # SVG
  ggsave(
    file.path(output_root, paste0(filename, ".svg")),
    plot = p,
    width = plot_width,
    height = plot_height
  )
  
  # TIFF
  ggsave(
    file.path(output_root, paste0(filename, ".tiff")),
    plot = p,
    width = plot_width,
    height = plot_height,
    dpi = 1200,
    compression = "lzw"
  )
  
  print(p)
}
