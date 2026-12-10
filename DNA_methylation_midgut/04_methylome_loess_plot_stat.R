suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# SETTINGS
# ============================================================

infile <- "input_files/methylome_for_dirichlet.tsv"

stats_file <- paste0(
  "results/dirichlet_regression/",
  "contrasts_HC_minus_NC_by_day_response.csv"
)

out_dir <- "results/methylome_loess"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

days <- c(1, 2, 3, 4, 10, 15, 22)

colors <- c(
  NC = "#44A7C4",
  HC = "#F99943"
)

# ============================================================
# LOAD RAW DATA
# ============================================================

df <- read_tsv(infile, show_col_types = FALSE) %>%
  filter(diet %in% c("NC", "HC")) %>%
  mutate(
    diet = factor(diet, levels = c("NC", "HC")),
    day_num = as.integer(gsub("[^0-9]", "", as.character(day))),
    day_pos = match(day_num, days),
    dC_pct = 100 * dC_rel,
    mdC_pct = 100 * mdC_rel,
    hmdC_pct = 100 * hmdC_rel
  ) %>%
  filter(!is.na(day_pos))

# ============================================================
# LONG FORMAT + LOQ STATUS
# ============================================================

df_long <- df %>%
  select(
    diet, day_num, day_pos,
    dC_pct, mdC_pct, hmdC_pct,
    concentration_range_dC,
    concentration_range_mdC,
    concentration_range_hmdC
  ) %>%
  pivot_longer(
    cols = c(dC_pct, mdC_pct, hmdC_pct),
    names_to = "response",
    values_to = "value"
  ) %>%
  mutate(
    concentration_range = case_when(
      response == "dC_pct"   ~ as.character(concentration_range_dC),
      response == "mdC_pct"  ~ as.character(concentration_range_mdC),
      response == "hmdC_pct" ~ as.character(concentration_range_hmdC)
    ),
    
    concentration_range_clean = trimws(
      tolower(concentration_range)
    ),
    
    loq_status = case_when(
      concentration_range_clean %in%
        c("below_loq", "above_loq") ~ "Outside LOQ",
      TRUE ~ "Within LOQ"
    ),
    
    loq_status = factor(
      loq_status,
      levels = c("Within LOQ", "Outside LOQ")
    ),
    
    point_colour = case_when(
      loq_status == "Outside LOQ" ~ "Outside LOQ",
      TRUE ~ as.character(diet)
    ),
    
    point_colour = factor(
      point_colour,
      levels = c("NC", "HC", "Outside LOQ")
    )
  )

# ============================================================
# LOAD BAYESIAN CONTRASTS
# ============================================================

stats <- read_csv(stats_file, show_col_types = FALSE) %>%
  mutate(
    day_num = as.integer(gsub("[^0-9]", "", as.character(day))),
    day_pos = match(day_num, days),
    
    response = recode(
      response,
      dC_rel = "dC_pct",
      mdC_rel = "mdC_pct",
      hmdC_rel = "hmdC_pct"
    ),
    
    # Annotate only when the 95% CrI excludes zero
    sig95 = lower95 > 0 | upper95 < 0,
    
    Pd = pmax(prob_pos, 1 - prob_pos),
    
    label = ifelse(
      sig95,
      sprintf("Pd = %.3f", Pd),
      ""
    )
  ) %>%
  filter(!is.na(day_pos))

# Check Bayesian contrasts
print(
  stats %>%
    select(response, day_num, estimate_pp,
           lower95_pp, upper95_pp, Pd, sig95),
  n = Inf
)

# ============================================================
# PLOTTING FUNCTION
# ============================================================

make_plot <- function(response_name, y_label) {
  
  dat <- df_long %>%
    filter(response == response_name, !is.na(value))
  
  # ==========================================================
  # DAILY MEANS FOR LOESS
  # ==========================================================
  
  means <- dat %>%
    group_by(diet, day_pos) %>%
    summarise(
      value = mean(value),
      .groups = "drop"
    )
  
  # ==========================================================
  # BAYESIAN CONTRASTS
  # ==========================================================
  
  stat_data <- stats %>%
    filter(
      response == response_name,
      sig95,
      response_name != "hmdC_pct"
    )
  
  # ==========================================================
  # POSITION BRACKETS
  # ==========================================================
  
  y_range <- diff(range(dat$value, na.rm = TRUE))
  
  if (y_range == 0) y_range <- 1
  
  ymax <- dat %>%
    group_by(day_pos) %>%
    summarise(
      ymax = max(value, na.rm = TRUE),
      .groups = "drop"
    )
  
  stat_data <- stat_data %>%
    left_join(ymax, by = "day_pos") %>%
    mutate(
      y_position = ymax + 0.12 * y_range,
      bracket_bottom = y_position - 0.035 * y_range,
      label_position = y_position + 0.07 * y_range
    )
  
  # ==========================================================
  # PLOT
  # ==========================================================
  
  ggplot(dat, aes(x = day_pos, y = value)) +
    
    # --------------------------------------------------------
  # Individual observations
  # Fill = diet
  # Shape = LOQ status
  # Black contours for all observations
  # --------------------------------------------------------
  
  geom_point(
    aes(
      fill = diet,
      shape = loq_status
    ),
    color = "black",
    stroke = 0.4,
    position = position_jitter(
      width = 0.12,
      height = 0
    ),
    alpha = 0.8,
    size = 3
  ) +
    
    # --------------------------------------------------------
  # LOESS fitted to daily means
  # --------------------------------------------------------
  
  geom_smooth(
    data = means,
    aes(
      x = day_pos,
      y = value,
      color = diet
    ),
    method = "loess",
    formula = y ~ x,
    span = 0.75,
    se = FALSE,
    linewidth = 1.2,
    inherit.aes = FALSE
  ) +
    
    # --------------------------------------------------------
  # Horizontal brackets
  # --------------------------------------------------------
  
  geom_segment(
    data = stat_data,
    aes(
      x = day_pos - 0.22,
      xend = day_pos + 0.22,
      y = y_position,
      yend = y_position
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
    
    # Left bracket ends
    
    geom_segment(
      data = stat_data,
      aes(
        x = day_pos - 0.22,
        xend = day_pos - 0.22,
        y = bracket_bottom,
        yend = y_position
      ),
      inherit.aes = FALSE,
      linewidth = 0.5
    ) +
    
    # Right bracket ends
    
    geom_segment(
      data = stat_data,
      aes(
        x = day_pos + 0.22,
        xend = day_pos + 0.22,
        y = bracket_bottom,
        yend = y_position
      ),
      inherit.aes = FALSE,
      linewidth = 0.5
    ) +
    
    # --------------------------------------------------------
  # Posterior probability of direction
  # --------------------------------------------------------
  
  geom_text(
    data = stat_data,
    aes(
      x = day_pos,
      y = label_position,
      label = label
    ),
    inherit.aes = FALSE,
    size = 4.5,
    color = "black"
  ) +
    
    # ========================================================
  # AXES
  # ========================================================
  
  scale_x_continuous(
    breaks = 1:7,
    labels = days
  ) +
    
    scale_y_continuous(
      expand = expansion(
        mult = c(0.05, 0.22)
      )
    ) +
    
    # ========================================================
  # COLORS
  # ========================================================
  
  # LOESS curve colors
  
  scale_color_manual(
    values = c(
      NC = "#44A7C4",
      HC = "#F99943"
    ),
    guide = "none"
  ) +
    
    # Individual point fill colors
    
    scale_fill_manual(
      values = c(
        NC = "#44A7C4",
        HC = "#F99943"
      ),
      name = "Diet"
    ) +
    
    # ========================================================
  # SHAPES
  # ========================================================
  
  scale_shape_manual(
    values = c(
      "Within LOQ" = 21,
      "Outside LOQ" = 24
    ),
    breaks = "Outside LOQ",
    name = NULL,
    labels = c(
      "Outside LOQ" = "Outside LOQ"
    )
  ) +
    
    # ========================================================
  # LEGENDS
  # ========================================================
  
  guides(
    fill = guide_legend(
      override.aes = list(
        shape = 21,
        color = "black",
        size = 4,
        alpha = 1
      ),
      order = 1
    ),
    
    shape = guide_legend(
      override.aes = list(
        fill = "white",
        color = "black",
        size = 4,
        alpha = 1
      ),
      order = 2
    )
  ) +
    
    # ========================================================
  # LABELS
  # ========================================================
  
  labs(
    x = "Sampling day",
    y = y_label,
    title = NULL
  ) +
    
    coord_cartesian(clip = "off") +
    
    # ========================================================
  # THEME
  # ========================================================
  
  theme_classic(base_size = 14) +
    
    theme(
      axis.title = element_text(size = 15),
      axis.text = element_text(
        size = 13,
        color = "black"
      ),
      legend.position = "bottom",
      plot.margin = margin(15, 15, 5, 20)
    )
}

# ============================================================
# GENERATE INDIVIDUAL PLOTS
# ============================================================

plots <- list(
  C = make_plot(
    "dC_pct",
    "C (%)"
  ),
  
  mC = make_plot(
    "mdC_pct",
    "5-mC (%)"
  ),
  
  hmC = make_plot(
    "hmdC_pct",
    "5-hmC (%)"
  )
)

# Display
print(plots$C)
print(plots$mC)
print(plots$hmC)

# ============================================================
# SAVE INDIVIDUAL PLOTS
# ============================================================

for (name in names(plots)) {
  
  ggsave(
    file.path(out_dir, paste0(name, "_loess.pdf")),
    plot = plots[[name]],
    width = 5.5,
    height = 4.5
  )
  
  ggsave(
    file.path(out_dir, paste0(name, "_loess.tiff")),
    plot = plots[[name]],
    device = "tiff",
    width = 5.5,
    height = 4.5,
    dpi = 1200,
    compression = "lzw"
  )
}

# ============================================================
# COMBINED FIGURE
# ============================================================

combined_methylome <- (
  plots$C /
    plots$mC /
    plots$hmC
) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom"
  )

print(combined_methylome)

# ============================================================
# SAVE COMBINED FIGURE
# ============================================================

ggsave(
  file.path(out_dir, "methylome_combined_loess.pdf"),
  combined_methylome,
  width = 6,
  height = 10
)

ggsave(
  file.path(out_dir, "methylome_combined_loess.tiff"),
  combined_methylome,
  device = "tiff",
  width = 6,
  height = 10,
  dpi = 1200,
  compression = "lzw"
)

# ============================================================
# SESSION INFORMATION
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)

message("Done. Figures saved in: ", out_dir)

