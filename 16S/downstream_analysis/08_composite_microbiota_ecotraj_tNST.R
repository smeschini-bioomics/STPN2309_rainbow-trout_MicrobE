suppressPackageStartupMessages({
  library(ecotraj)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(cowplot)
  library(gridGraphics)
  library(svglite)
})

# SETTINGS
ECO_DIR <- "ecotraj_results"
NST_DIR <- "tNST_results"
OUT_DIR <- "Composite_ecotraj_tNST"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cols <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)

compartments <- c("Digesta", "Mucus")

days <- c(1, 2, 3, 4, 10, 15, 22)
day_codes <- sprintf("day_%02d", days)

interval_labels <- c(
  "1–2", "2–3", "3–4",
  "4–10", "10–15", "15–22"
)


# GRAPHICAL PARAMETERS
BASE_SIZE  <- 14
AXIS_TITLE <- 14
AXIS_TEXT  <- 13
LEGEND_SIZE <- 13
POINT_SIZE <- 2.5
LINE_WIDTH <- 0.8
ERROR_WIDTH <- 0.6
STAR_SIZE <- 7


# LOAD SAVED RESULTS
eco_results <- readRDS(
  file.path(ECO_DIR, "ecotraj_results.rds")
)
nst_df <- read.csv(
  file.path(NST_DIR, "tNST_temporal_estimates_CI.csv")
)
nst_stats <- read.csv(
  file.path(NST_DIR, "tNST_NC_vs_HC_statistics.csv")
)


# EXTRACT BRAY–CURTIS TRAJECTORY SPEEDS
speed_df <- bind_rows(
  lapply(compartments, function(comp) {
    
    speeds <- ecotraj::trajectorySpeeds(
      eco_results[[comp]]
    )
    
    as.data.frame(speeds[, 1:6, drop = FALSE]) %>%
      tibble::rownames_to_column("Diet") %>%
      pivot_longer(
        cols = -Diet,
        names_to = "Interval",
        values_to = "Speed"
      ) %>%
      group_by(Diet) %>%
      mutate(Day = days[-1]) %>%
      ungroup() %>%
      mutate(Compartment = comp)
  })
) %>%
  mutate(
    Diet = factor(Diet, levels = c("NC", "HC")),
    Interval = factor(
      Day,
      levels = days[-1],
      labels = interval_labels
    )
  )


# FORMAT tNST DATA
nst_df <- nst_df %>%
  mutate(
    Day = factor(Day, levels = day_codes),
    Diet = factor(Diet, levels = c("NC", "HC"))
  )

# tNST SIGNIFICANCE
sig_df <- nst_stats %>%
  mutate(
    Compartment = recode(
      Compartment,
      digesta = "Digesta",
      mucus = "Mucus"
    ),
    
    Day = factor(Day, levels = day_codes),
    
    Stars = case_when(
      P_raw < 0.001 ~ "***",
      P_raw < 0.01  ~ "**",
      P_raw < 0.05  ~ "*",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Stars)) %>%
  left_join(
    nst_df %>%
      group_by(Compartment, Day) %>%
      summarise(
        y = max(CI_high, NST, na.rm = TRUE) + 7,
        .groups = "drop"
      ),
    by = c("Compartment", "Day")
  ) %>%
  mutate(y = pmin(y, 97))


# COMMON THEME
theme_pub <- theme_classic(base_size = BASE_SIZE) +
  theme(
    # Y-axis title
    axis.title.y = element_text(
      size = 18,
      color = "black"
    ),
    
    # X-axis title
    axis.title.x = element_text(
      size = 16,
      color = "black"
    ),
    
    # Y-axis numerical labels
    axis.text.y = element_text(
      size = 16,
      color = "black"
    ),
    
    # X-axis tick labels
    axis.text.x = element_text(
      size = 16,
      color = "black",
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    
    legend.position = "none",
    legend.title = element_blank(),
    legend.text = element_text(size = LEGEND_SIZE)
  )


# ECOLOGICAL TRAJECTORIES — BRAY–CURTIS
pcoa_plot <- function(comp) {
  
  cowplot::as_grob(function() {
    
    par(
      mar = c(5.5, 5.5, 1, 1),
      mgp = c(3, 0.7, 0),
      las = 1,
      cex.axis = 0.85,
      cex.lab = 1.3
    )
    
    traj <- eco_results[[comp]]
    
    ord <- ecotraj::trajectoryPCoA(
      traj,
      traj.colors = cols,
      survey.labels = FALSE,
      time.labels = FALSE,
      lwd = 2,
      length = 0.08
    )
    
    xy <- ord$points
    diet <- as.character(traj$metadata$sites)
    
    points(
      xy[, 1],
      xy[, 2],
      pch = 21,
      bg = cols[diet],
      col = "black",
      cex = 1.4
    )
    
    for (i in seq_len(nrow(xy))) {
      
      text(
        xy[i, 1],
        xy[i, 2],
        labels = traj$metadata$times[i],
        pos = ifelse(diet[i] == "NC", 3, 1),
        col = cols[diet[i]],
        cex = 1.2,
        font = 2,
        offset = 0.5,
        xpd = TRUE
      )
    }
  })
}


# TRAJECTORY SPEED
speed_plot <- function(comp) {
  
  ggplot(
    filter(speed_df, Compartment == comp),
    aes(Interval, Speed, color = Diet, group = Diet)
  ) +
    
    geom_line(linewidth = LINE_WIDTH) +
    
    geom_point(size = POINT_SIZE) +
    
    scale_color_manual(values = cols) +
    
    scale_y_continuous(n.breaks = 4) +
    
    labs(
      x = "Interval (days)",
      y = expression("Speed (day"^{-1}*")")
    ) +
    
    theme_pub
}

# TAXONOMIC NST
nst_plot <- function(comp) {
  
  ggplot(
    filter(nst_df, Compartment == comp),
    aes(Day, NST, color = Diet, group = Diet)
  ) +
    
    geom_hline(
      yintercept = 50,
      linetype = "dashed",
      color = "grey60",
      linewidth = 0.5
    ) +
    
    geom_line(linewidth = LINE_WIDTH) +
    
    geom_errorbar(
      aes(
        ymin = CI_low,
        ymax = CI_high
      ),
      width = 0.15,
      linewidth = ERROR_WIDTH
    ) +
    
    geom_point(size = POINT_SIZE) +
    
    geom_text(
      data = filter(sig_df, Compartment == comp),
      aes(Day, y, label = Stars),
      inherit.aes = FALSE,
      color = "black",
      size = STAR_SIZE,
      fontface = "bold"
    ) +
    
    scale_color_manual(values = cols) +
    
    scale_x_discrete(
      labels = setNames(days, day_codes)
    ) +
    
    scale_y_continuous(
      breaks = seq(0, 100, 25)
    ) +
    
    coord_cartesian(ylim = c(0, 100)) +
    
    labs(
      x = "Day",
      y = "tNST (%)"
    ) +
    
    theme_pub
}



# GENERATE SIX PLOTS
# Row 1 — Ecological trajectories
p1 <- pcoa_plot("Digesta")
p2 <- pcoa_plot("Mucus")
# Row 2 — Trajectory speed
p3 <- speed_plot("Digesta")
p4 <- speed_plot("Mucus") +
  theme(axis.title.y = element_blank())
# Row 3 — Taxonomic NST
p5 <- nst_plot("Digesta")
p6 <- nst_plot("Mucus") +
  theme(axis.title.y = element_blank())

# SHARED LEGEND
shared_legend <- get_legend(
  p3 +
    guides(
      color = guide_legend(
        override.aes = list(
          size = 4,
          linewidth = 1.5
        )
      )
    ) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(
        size = 18,
        face = "bold"
      ),
      legend.key.width = grid::unit(1, "cm")
    )
)

# COMPOSITE FIGURE
panels <- plot_grid(
  p1, p2,
  p3, p4,
  p5, p6,
  
  ncol = 2,
  nrow = 3
)

composite <- plot_grid(
  panels,
  shared_legend,
  ncol = 1,
  rel_heights = c(1, 0.06)
)

print(composite)

# EXPORT DIMENSIONS
W <- 8
H <- 12


# PDF
ggsave(
  file.path(OUT_DIR, "Composite_ecotraj_tNST.pdf"),
  composite,
  device = cairo_pdf,
  width = W,
  height = H,
  units = "in",
  bg = "white"
)

# TIFF — 1200 dpi
ggsave(
  file.path(OUT_DIR, "Composite_ecotraj_tNST.tiff"),
  composite,
  width = W,
  height = H,
  units = "in",
  dpi = 1200,
  compression = "lzw",
  bg = "white"
)

