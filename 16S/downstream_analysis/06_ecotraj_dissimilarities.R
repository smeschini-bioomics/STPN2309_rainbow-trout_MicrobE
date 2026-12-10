library(microeco)
library(ecotraj)
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)
library(gridGraphics)

# Settings
days <- c(1, 2, 3, 4, 10, 15, 22)

diet_colors <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)

output_dir <- "ecotraj_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load rarefied datasets
load("RData/16s_dataset_dig_rarefied.RData")
load("RData/16s_dataset_mucus_rarefied.RData")

datasets <- list(
  Digesta = mt_dig_rarefied,
  Mucus = mt_mucus_rarefied
)

# Prepare community states
prepare_communities <- function(mt) {
  
  otu <- t(as.matrix(mt$otu_table))
  
  meta <- as.data.frame(mt$sample_table)
  meta <- meta[rownames(otu), , drop = FALSE]
  
  stopifnot(
    identical(rownames(otu), rownames(meta)),
    !anyNA(meta$Diet),
    !anyNA(meta$Day)
  )
  
  meta$Day_number <- as.integer(
    sub("day_", "", as.character(meta$Day))
  )
  
  groups <- expand.grid(
    Day = days,
    Diet = c("NC", "HC"),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  community <- do.call(
    rbind,
    lapply(seq_len(nrow(groups)), function(i) {
      
      samples <- rownames(meta)[
        as.character(meta$Diet) == groups$Diet[i] &
          meta$Day_number == groups$Day[i]
      ]
      
      stopifnot(length(samples) > 0)
      
      colSums(otu[samples, , drop = FALSE])
    })
  )
  
  rownames(community) <- paste0(
    groups$Diet,
    "_day_",
    sprintf("%02d", groups$Day)
  )
  
  list(
    community = community,
    groups = groups
  )
}

# Bray-Curtis ecological trajectories
run_ecotraj <- function(mt) {
  
  input <- prepare_communities(mt)
  
  community_rel <- vegan::decostand(
    input$community,
    method = "total"
  )
  
  D_bray <- vegan::vegdist(
    community_rel,
    method = "bray"
  )
  
  ecotraj::defineTrajectories(
    D_bray,
    sites = input$groups$Diet,
    surveys = match(input$groups$Day, days),
    times = input$groups$Day
  )
}

results <- lapply(datasets, run_ecotraj)

# Trajectory speeds
speed_df <- bind_rows(
  lapply(names(results), function(compartment) {
    
    speeds <- ecotraj::trajectorySpeeds(
      results[[compartment]]
    )
    
    as.data.frame(speeds[, 1:6, drop = FALSE]) %>%
      tibble::rownames_to_column("Diet") %>%
      pivot_longer(
        cols = -Diet,
        names_to = "Interval",
        values_to = "Speed"
      ) %>%
      mutate(
        Compartment = compartment,
        Day = rep(days[-1], times = 2)
      )
  })
)

speed_df$Diet <- factor(
  speed_df$Diet,
  levels = c("NC", "HC")
)

speed_df$Interval <- factor(
  speed_df$Day,
  levels = days[-1],
  labels = c(
    "1–2", "2–3", "3–4",
    "4–10", "10–15", "15–22"
  )
)

# PCoA visualization
pcoa <- function(compartment) {
  
  cowplot::as_grob(function() {
    
    par(mar = c(4, 4, 1, 1))
    
    traj <- results[[compartment]]
    
    ord <- ecotraj::trajectoryPCoA(
      traj,
      traj.colors = diet_colors,
      survey.labels = FALSE,
      time.labels = FALSE,
      lwd = 2,
      length = 0.08
    )
    
    xy <- ord$points
    diet <- traj$metadata$sites
    
    points(
      xy,
      pch = 21,
      bg = diet_colors[diet],
      cex = 1.3
    )
    
    for (i in seq_len(nrow(xy))) {
      text(
        xy[i, 1],
        xy[i, 2],
        labels = traj$metadata$times[i],
        pos = ifelse(diet[i] == "NC", 3, 1),
        col = diet_colors[diet[i]],
        cex = 1.1
      )
    }
    
    legend(
      "topright",
      names(diet_colors),
      col = diet_colors,
      lwd = 2,
      bty = "n"
    )
  })
}

# Trajectory speed visualization
speed_plot <- function(compartment) {
  
  ggplot(
    filter(speed_df, Compartment == compartment),
    aes(
      Interval,
      Speed,
      color = Diet,
      group = Diet
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.8) +
    scale_color_manual(values = diet_colors) +
    labs(
      x = "Sampling interval (days)",
      y = expression(
        "Bray–Curtis trajectory speed (day"^{-1}*")"
      )
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "top",
      legend.title = element_blank()
    )
}

# Panel titles
panel <- function(plot, title) {
  
  ggdraw() +
    draw_label(
      title,
      x = 0.5,
      y = 0.96,
      fontface = "bold",
      size = 14
    ) +
    draw_plot(
      plot,
      y = 0,
      height = 0.90
    )
}

# Composite figure
composite <- plot_grid(
  panel(pcoa("Digesta"), "Digesta — PCoA"),
  panel(speed_plot("Digesta"), "Digesta — Trajectory speed"),
  panel(pcoa("Mucus"), "Mucus — PCoA"),
  panel(speed_plot("Mucus"), "Mucus — Trajectory speed"),
  ncol = 2,
  rel_widths = c(1, 1.1)
)

print(composite)

# Export results
saveRDS(
  results,
  file.path(output_dir, "ecotraj_results.rds")
)

write.csv(
  speed_df,
  file.path(output_dir, "Bray_trajectory_speeds.csv"),
  row.names = FALSE
)

# Export figures
ggsave(
  file.path(output_dir, "Composite_PCoA_Speed.pdf"),
  composite,
  width = 8,
  height = 7.5
)

ggsave(
  file.path(output_dir, "Composite_PCoA_Speed.tiff"),
  composite,
  width = 8,
  height = 7.5,
  dpi = 1200,
  compression = "lzw"
)

# Session information
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)