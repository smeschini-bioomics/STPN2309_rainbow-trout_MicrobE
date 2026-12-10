suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# SETTINGS

files <- c(
  Midgut = "input_files/H3_H4_midgut_batch_corrected_limma.rds",
  Liver  = "input_files/H3_H4_liver_batch_corrected_limma.rds"
)

outdir <- "histone_modifications"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

day_numbers <- c(1, 2, 3, 4, 10, 15, 22)
days <- sprintf("day_%02d", day_numbers)
day_labels <- paste("Day", day_numbers)

diet_cols <- c(
  NC = "#44a7c4",
  HC = "#f99943"
)

class_colors <- c(
  "Acetylation" = "#B2182B",
  "Methylation" = "#4D4D4D",
  "Lactylation" = "#009E73"
)

classes <- c("Acetylation", "Methylation", "Lactylation")


# LOAD DATA AND CALCULATE PTM Z-SCORES
metadata <- readRDS("metadata_for_omics_data.rds")$metadata %>%
  as.data.frame() %>%
  rownames_to_column("sample_id")

dat <- lapply(names(files), function(t) {
  
  x <- readRDS(files[[t]])[["ptm_batch_corrected_limma"]]
  
  as.data.frame(x) %>%
    rownames_to_column("sample_id") %>%
    pivot_longer(-sample_id, names_to = "PTM", values_to = "value") %>%
    left_join(
      metadata %>% select(sample_id, diet, day_categ),
      by = "sample_id"
    ) %>%
    filter(
      diet %in% c("NC", "HC"),
      day_categ %in% days,
      !str_detect(PTM, regex("bu/me1", ignore_case = TRUE))
    ) %>%
    mutate(
      tissue = t,
      is_ac = str_detect(PTM, regex("ac(\\||$)", ignore_case = TRUE)),
      is_me = str_detect(PTM, regex("me[123]\\**(\\||$)", ignore_case = TRUE)),
      is_la = str_detect(PTM, regex("la(\\||$)", ignore_case = TRUE)),
      Class = case_when(
        is_la ~ "Lactylation",
        is_ac ~ "Acetylation",
        is_me ~ "Methylation",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(
      !is.na(Class),
      !(tissue == "Liver" & Class == "Lactylation")
    ) %>%
    group_by(PTM) %>%
    mutate(
      z = if (sum(is.finite(value)) > 1 &&
              sd(value, na.rm = TRUE) > 0) {
        as.numeric(scale(value))
      } else {
        NA_real_
      }
    ) %>%
    ungroup()
  
}) %>%
  bind_rows() %>%
  filter(is.finite(z)) %>%
  mutate(
    tissue = factor(tissue, levels = c("Midgut", "Liver")),
    diet = factor(diet, levels = c("NC", "HC")),
    Class = factor(Class, levels = classes),
    Day = factor(day_labels[match(day_categ, days)], levels = day_labels)
  )

# Check retained PTMs
ptm_inventory <- dat %>%
  distinct(tissue, Class, PTM) %>%
  arrange(tissue, Class, PTM)

print(ptm_inventory, n = Inf)

write.csv(
  ptm_inventory,
  file.path(outdir, "PTM_inventory.csv"),
  row.names = FALSE
)

# INDIVIDUAL PTM TRAJECTORIES
ptm_means <- dat %>%
  group_by(tissue, Class, diet, PTM, Day) %>%
  summarise(mean_z = mean(z), .groups = "drop")

# Acetylation and methylation: NC and HC together, colored by diet.
plot_spaghetti <- function(t, cl) {
  df <- ptm_means %>%
    filter(tissue == t, Class == cl)

  ggplot(df, aes(
    x = Day,
    y = mean_z,
    colour = diet,
    group = interaction(PTM, diet)
  )) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey65", linewidth = 0.6) +
    geom_line(linewidth = 0.75, alpha = 0.7) +
    geom_point(size = 1.7, alpha = 0.85) +
    scale_colour_manual(values = diet_cols, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    labs(title = paste(t, cl), x = NULL,
         y = "Mean standardized PTM abundance", colour = "Diet") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(face = "bold", size = 9, angle = 0, hjust = 1),
      axis.title.y = element_text(size = 10),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

p_mid_ac <- plot_spaghetti("Midgut", "Acetylation")
p_liv_ac <- plot_spaghetti("Liver",  "Acetylation")
p_mid_me <- plot_spaghetti("Midgut", "Methylation")
p_liv_me <- plot_spaghetti("Liver",  "Methylation")

# Midgut acetylation vs lactylation: colors = PTM class; facets = diet.
plot_ac_la <- function() {
  df <- ptm_means %>%
    filter(tissue == "Midgut", Class %in% c("Acetylation", "Lactylation"))

  ggplot(df, aes(
    x = Day,
    y = mean_z,
    colour = Class,
    group = interaction(PTM, diet)
  )) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey65", linewidth = 0.6) +
    geom_line(linewidth = 0.75, alpha = 0.7) +
    geom_point(size = 1.7, alpha = 0.85) +
    facet_grid(diet ~ ., scales = "fixed") +
    scale_colour_manual(
      values = class_colors[c("Acetylation", "Lactylation")],
      breaks = c("Acetylation", "Lactylation")
    ) +
    scale_x_discrete(drop = FALSE) +
    labs(title = "Midgut Acetylation vs Lactylation", x = NULL,
         y = "Mean standardized PTM abundance", colour = "Modification") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(face = "bold", size = 9, angle = 0, hjust = 1),
      axis.title.y = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 11),
      strip.background = element_rect(fill = "grey93", colour = NA),
      panel.spacing = grid::unit(0.5, "cm"),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

p_ac_la <- plot_ac_la()


# COMPOSITE SCORES PER FISH
scores <- dat %>%
  group_by(tissue, Class, sample_id, diet, Day) %>%
  summarise(
    score = mean(z),
    n_ptms = n(),
    .groups = "drop"
  )

# WELCH TESTS
tests <- scores %>%
  group_by(tissue, Class, Day) %>%
  group_modify(~ {
    
    nc <- .x$score[.x$diet == "NC"]
    hc <- .x$score[.x$diet == "HC"]
    
    tibble(
      n_NC = length(nc),
      n_HC = length(hc),
      mean_NC = mean(nc),
      mean_HC = mean(hc),
      difference = mean(hc) - mean(nc),
      p_value = t.test(hc, nc, var.equal = FALSE)$p.value
    )
    
  }) %>%
  ungroup() %>%
  group_by(tissue, Class) %>%
  mutate(p_FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    direction = factor(
      if_else(difference > 0, "HC > NC", "NC > HC"),
      levels = c("NC > HC", "HC > NC")
    ),
    magnitude = abs(difference),
    stars = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    FDR_sig = !is.na(p_FDR) & p_FDR < 0.05
  )

print(tests, n = Inf)


# INTEGRATED BUBBLE HEATMAP
p_bubble <- ggplot(
  tests,
  aes(x = Day, y = Class)
) +
  geom_point(
    aes(size = magnitude, fill = direction),
    shape = 21,
    colour = "black",
    stroke = 0.3
  ) +
  geom_point(
    data = tests %>% filter(FDR_sig),
    aes(size = magnitude, colour = "FDR < 0.05"),
    shape = 21,
    fill = NA,
    stroke = 1.5
  ) +
  geom_text(
    aes(label = stars),
    fontface = "bold",
    size = 5
  ) +
  facet_grid(
    tissue ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_manual(
    name = NULL,
    values = c(
      "NC > HC" = "#44a7c4",
      "HC > NC" = "#f99943"
    ),
    guide = guide_legend(
      position = "bottom",
      direction = "horizontal",
      override.aes = list(size = 6),
      order = 1
    )
  ) +
  
  scale_colour_manual(
    name = NULL,
    values = c("FDR < 0.05" = "green4"),
    guide = guide_legend(
      position = "bottom",
      override.aes = list(
        shape = 21,
        size = 6,
        fill = NA,
        stroke = 1.5
      ),
      order = 2
    )
  ) +
  
  scale_size_area(
    name = "|HC − NC| (Z-score)",
    max_size = 14,
    guide = guide_legend(
      position = "right",
      direction = "vertical",
      order = 3
    )
  ) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Welch's t-test",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(face = "bold", size = 9),
    axis.text.y = element_text(face = "bold", size = 10),
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "grey90"),
    panel.background = element_rect(fill = "grey94"),
    panel.grid = element_blank(),
    
    # Legends
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.7, "cm"),
    legend.spacing.x = grid::unit(0.3, "cm")
  )

p_bubble

# Save individual bubble heatmap — PDF
ggsave(
  file.path(outdir, "Integrated_Bubble_Heatmap.pdf"),
  plot = p_bubble,
  width = 7,
  height = 3.5,
  units = "in"
)

# Save individual bubble heatmap — TIFF
ggsave(
  file.path(outdir, "Integrated_Bubble_Heatmap.tiff"),
  plot = p_bubble,
  width = 7,
  height = 3.5,
  units = "in",
  dpi = 1200,
  compression = "lzw"
)

# 7. SAVE INDIVIDUAL FIGURES


plots <- list(
  Midgut_Acetylation = p_mid_ac,
  Liver_Acetylation = p_liv_ac,
  Midgut_Methylation = p_mid_me,
  Liver_Methylation = p_liv_me,
  Midgut_Acetylation_vs_Lactylation = p_ac_la
)

for (nm in names(plots)) {
  ggsave(file.path(outdir, paste0(nm, ".pdf")),
         plot = plots[[nm]], width = 6, height = 4.5, units = "in")
  ggsave(file.path(outdir, paste0(nm, ".tiff")),
         plot = plots[[nm]], width = 6, height = 4.5, units = "in",
         dpi = 1200, compression = "lzw")
}


# COMPOSITE FIGURE
# Collect the same diet legend across the four left plots.
p_left <- (
  p_mid_ac /
  p_liv_ac /
  p_mid_me /
  p_liv_me
) +
  plot_layout(ncol = 1, guides = "collect") &
  theme(legend.position = "bottom")

# Give Ac vs La more height than the smaller bubble heatmap.
p_right <- (
  p_ac_la /
    p_bubble
) +
  plot_layout(
    heights = c(2.5, 1.5)
  )

# The right column is wider for readable Ac vs La facets and bubble labels.
p_composite <- (
  p_left | p_right
) +
  plot_layout(
    widths = c(1, 1)
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.title = element_text(face = "bold", size = 16),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 12)
  )
print(p_composite)

ggsave(file.path(outdir, "Histone_Modifications_Composite.pdf"),
       plot = p_composite, width = 16, height = 15, units = "in")

ggsave(file.path(outdir, "Histone_Modifications_Composite.tiff"),
       plot = p_composite, width = 16, height = 15, units = "in",
       dpi = 1200, compression = "lzw")


# EXPORT STATISTICS
write.csv(
  ptm_means,
  file.path(outdir, "Individual_PTM_mean_Zscores.csv"),
  row.names = FALSE
)

write.csv(
  scores,
  file.path(outdir, "Composite_scores_per_fish.csv"),
  row.names = FALSE
)

write.csv(
  tests,
  file.path(outdir, "Global_Welch_tests.csv"),
  row.names = FALSE
)