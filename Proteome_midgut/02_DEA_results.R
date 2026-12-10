# libraries
library(dplyr)
library(stringr)
library(ggplot2)

# load dataset
load("MSDAP_midgut_tank/2026-10-08_23-25-01/dataset.RData")

# Output directory
OUTPUT_DIR <- "02_DEA_results"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Prepare data
de_dot <- dataset$de_proteins %>%
  mutate(
    contrast_clean = str_extract(
      contrast,
      regex(
        "NC_day_(\\d+)\\s+vs\\s+HC_day_\\1",
        ignore_case = TRUE
      )
    ),
    day = as.integer(
      str_match(contrast_clean, "day_(\\d+)")[, 2]
    )
  ) %>%
  filter(
    !is.na(contrast_clean),
    !is.na(day),
    !str_detect(protein_id, fixed("Cont_")),
    is.finite(foldchange.log2),
    is.finite(qvalue)
  )

# Count tested and significant proteins
dot_data <- de_dot %>%
  mutate(
    direction = case_when(
      qvalue < 0.05 & foldchange.log2 > 0 ~ "HC > NC",
      qvalue < 0.05 & foldchange.log2 < 0 ~ "HC < NC",
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(day, contrast_clean, dea_algorithm) %>%
  mutate(
    n_tested = n_distinct(protein_id)
  ) %>%
  filter(!is.na(direction)) %>%
  group_by(day, contrast_clean, dea_algorithm, direction, n_tested) %>%
  summarise(
    n_proteins = n_distinct(protein_id),
    .groups = "drop"
  ) %>%
  mutate(
    pct_proteins = 100 * n_proteins / n_tested,
    
    day = factor(day, levels = c(1, 2, 3, 4, 10, 15, 22)),
    
    direction = factor(
      direction,
      levels = c("HC > NC", "HC < NC")
    ),
    
    dea_algorithm = factor(
      dea_algorithm,
      levels = c(
        "deqms", "ebayes", "msempire",
        "msqrob", "msqrobsum"
      )
    )
  )

print(dot_data)

#------------------------------------------------------------
# Plot
#------------------------------------------------------------
p <- ggplot(
  dot_data,
  aes(x = direction, y = dea_algorithm, size = pct_proteins, colour = direction)
) +
  geom_point(alpha = 0.80) +
  geom_text(
    aes(
      label = n_proteins,
      vjust = ifelse(direction == "HC > NC", -0.8, 1.5)
    ),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ day,
    nrow = 1,
    labeller = labeller(day = function(d) paste("Day", d))
  ) +
  scale_size_area(
    name = "Significant proteins (%)\n(q-value < 0.05)",
    limits = c(0, 35),
    breaks = seq(0, 35, 5),
    max_size = 20
  ) +
  scale_colour_manual(
    name = "Direction\n(HC vs NC)",
    values = c("HC < NC" = "#44a7c4", "HC > NC" = "#f99943"),
    labels = c("HC < NC" = "HC < NC", "HC > NC" = "HC > NC")
  ) +
  coord_cartesian(clip = "off") +
  guides(
    colour = guide_legend(override.aes = list(size = 6))
  ) +
  labs(
    #title = "Midgut Proteome DEA",
    x = NULL,
    y = "DEA Algorithm"
  ) +
  theme_gray(base_size = 14) +
  theme(
    plot.title = element_text(size = 22,
                              face = "bold",
                              family = "mono",
                              hjust = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 18),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 18),
    legend.position = "right",
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    axis.title.y = element_text(size = 18, face = "bold"),
    plot.margin = margin(5.5, 25, 5.5, 5.5)
  )

print(p)


# Save outputs
saveRDS(
  p,
  file = file.path(
    OUTPUT_DIR,
    "dea_dotplot_qvalue.rds"
  )
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUTPUT_DIR, "sessionInfo.txt")
)

ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "dea_dotplot_qvalue.tiff"
  ),
  plot = p,
  width = 11.5,
  height = 7,
  units = "in",
  dpi = 1200,
  compression = "lzw"
)

ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "dea_dotplot_qvalue.pdf"
  ),
  plot = p,
  width = 11.5,
  height = 7,
  units = "in"
)



# ============================================================
# DEA DOT PLOT — MSQROB & MSQROBSUM ONLY
# ============================================================

# Filter algorithms
dot_data_rob <- dot_data %>%
  filter(
    dea_algorithm %in% c("msqrob", "msqrobsum")
  ) %>%
  mutate(
    dea_algorithm = droplevels(dea_algorithm)
  )

# Plot
p_rob <- ggplot(
  dot_data_rob,
  aes(
    x = direction,
    y = dea_algorithm,
    size = pct_proteins,
    colour = direction
  )
) +
  geom_point(alpha = 0.80) +
  geom_text(
    aes(
      label = n_proteins,
      vjust = ifelse(direction == "HC > NC", -0.8, 1.5)
    ),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ day,
    nrow = 1,
    labeller = labeller(day = function(d) paste("Day", d))
  ) +
  scale_size_area(
    name = "Significant proteins (%)\n(q-value < 0.05)",
    limits = c(0, 35),
    breaks = c(0, 10, 20, 30),
    labels = function(x) paste0(x, "%"),
    max_size = 20
  ) +
  scale_colour_manual(
    name = "Direction\n(HC vs NC)",
    values = c(
      "HC < NC" = "#44a7c4",
      "HC > NC" = "#f99943"
    )
  ) +
  coord_cartesian(clip = "off") +
  guides(
    colour = guide_legend(
      override.aes = list(size = 6)
    )
  ) +
  labs(
    x = NULL,
    y = "DEA Algorithm"
  ) +
  theme_gray(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 18),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 18),
    legend.position = "right",
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    axis.title.y = element_text(size = 18, face = "bold"),
    plot.margin = margin(5.5, 25, 5.5, 5.5)
  )

print(p_rob)


# ============================================================
# SAVE OUTPUTS
# ============================================================

saveRDS(
  p_rob,
  file = file.path(
    OUTPUT_DIR,
    "dea_dotplot_msqrob_msqrobsum.rds"
  )
)

ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "dea_dotplot_msqrob_msqrobsum.tiff"
  ),
  plot = p_rob,
  width = 11.5,
  height = 4.5,
  units = "in",
  dpi = 1200,
  compression = "lzw"
)

ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "dea_dotplot_msqrob_msqrobsum.pdf"
  ),
  plot = p_rob,
  width = 11.5,
  height = 4.5,
  units = "in"
)
