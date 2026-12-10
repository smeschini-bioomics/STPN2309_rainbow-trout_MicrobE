library(microeco)
library(ggplot2)
library(ggalluvial)
library(dplyr)

# Load data
load("RData/16s_dataset_microViz.RData")
mt <- mt_abund

# Output directory
output_dir <- "barplot_alluvional"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Genus abundances
t1 <- trans_abund$new(
  dataset = mt,
  taxrank = "Genus",
  ntaxa = NULL,
  groupmean = "sample_type_diet_day"
)

# Select the top 10 genera excluding Malacoplasma
selected_genera <- t1$data_abund %>%
  filter(
    !grepl("Malacoplasma", Taxonomy, ignore.case = TRUE),
    Taxonomy != "Others"
  ) %>%
  group_by(Taxonomy) %>%
  summarise(
    Mean_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  slice_max(Mean_abundance, n = 10, with_ties = FALSE) %>%
  pull(Taxonomy)

# Group remaining genera as Others
t1$data_abund <- t1$data_abund %>%
  mutate(
    Taxonomy = case_when(
      grepl("Malacoplasma", Taxonomy, ignore.case = TRUE) ~ "Malacoplasma",
      Taxonomy %in% selected_genera ~ Taxonomy,
      TRUE ~ "Others"
    )
  ) %>%
  group_by(Sample, Taxonomy) %>%
  summarise(
    Abundance = sum(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

# Restore metadata after aggregation
group_info <- mt$sample_table %>%
  distinct(sample_type_diet_day, sample_type_diet, Day_clean) %>%
  mutate(
    sample_type_diet_day = as.character(sample_type_diet_day),
    Day_clean = factor(
      Day_clean,
      levels = paste("Day", c(1, 2, 3, 4, 10, 15, 22))
    ),
    sample_type_diet = factor(
      sample_type_diet,
      levels = c("Digesta_NC", "Digesta_HC", "Mucus_NC", "Mucus_HC")
    )
  ) %>%
  arrange(sample_type_diet, Day_clean)

t1$data_abund <- t1$data_abund %>%
  mutate(Sample = as.character(Sample)) %>%
  left_join(
    group_info,
    by = c("Sample" = "sample_type_diet_day")
  )

stopifnot(!anyNA(t1$data_abund$sample_type_diet))

group_order <- group_info$sample_type_diet_day

t1$data_abund$Sample <- factor(
  t1$data_abund$Sample,
  levels = group_order
)

# Genus colours
genus_colors <- c(
  setNames(
    grDevices::hcl.colors(length(selected_genera), palette = "Dark 3"),
    selected_genera
  ),
  Malacoplasma = "#C94F55",
  Others = "#737373"
)

# Alluvial plot
p <- t1$plot_bar(
  bar_full = TRUE,
  use_alluvium = TRUE,
  clustering = FALSE,
  facet = "sample_type_diet",
  order_x = group_order,
  color_values = genus_colors,
  others_color = "#737373",
  xtext_angle = 90
) +
  scale_fill_manual(values = genus_colors) +
  facet_wrap(
    ~ sample_type_diet,
    nrow = 1,
    scales = "free_x",
    labeller = labeller(
      sample_type_diet = function(x) gsub("_", " ", x)
    )
  ) +
  scale_x_discrete(
    labels = setNames(
      as.character(group_info$Day_clean),
      group_info$sample_type_diet_day
    ),
    drop = TRUE
  ) +
  labs(
    x = NULL,
    y = "Mean relative abundance (%)",
    fill = "Genus"
  ) +
  theme_classic(base_size = 18) +
  theme(
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    panel.spacing = grid::unit(0.8, "lines")
  ) +
  guides(
    colour = "none",
    fill = guide_legend(title = "Genus")
  )

print(p)

# Export figures
ggsave(
  file.path(output_dir, "barplot_alluvial.tiff"),
  p,
  width = 15,
  height = 5,
  units = "in",
  dpi = 1200,
  compression = "lzw",
  bg = "white"
)

ggsave(
  file.path(output_dir, "barplot_alluvial.pdf"),
  p,
  width = 15,
  height = 5,
  device = cairo_pdf,
  bg = "white"
)