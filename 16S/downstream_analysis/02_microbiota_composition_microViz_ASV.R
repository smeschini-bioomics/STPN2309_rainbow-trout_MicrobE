library(phyloseq)
library(microViz)
library(dplyr)
library(forcats)
library(scales)
library(ggplot2)
library(microeco)
library(file2meco)
library(RColorBrewer)
library(cowplot)
library(ggside)


# set output directory
rdata_path <- file.path("RData", "16s_dataset_microViz.RData")
output_dir <- "microbiota_composition_microViz"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(
  capture.output(sessionInfo()),
  con = file.path(output_dir, "sessionInfo.txt")
)

# Confirm that the input RData file exists
if (!file.exists(rdata_path)) {
  stop("Input file not found: ", rdata_path)
}

# load dataset
load(rdata_path)

# Convert microeco object to phyloseq
ps_raw <- meco2phyloseq(mt_abund)

# Add the original ASV identifiers as a unique taxonomic rank
ps_fixed <- ps_raw %>%
  tax_fix() %>%
  tax_agg(rank = "ASV")
ps_fixed
rank_names(ps_fixed)

group_levels <- c("Digesta", "Mucus")

group_cols <- setNames(
  RColorBrewer::brewer.pal(n = 4, name = "Dark2"),
  group_levels
)

sd <- data.frame(sample_data(ps_fixed))

sd$sample_type <- factor(
  sd$sample_type,
  levels = group_levels
)

sample_data(ps_fixed) <- sample_data(sd)

bar_ASV <- ps_fixed %>%
  comp_barplot(
    tax_level = "ASV",
    n_taxa = 5,
    facet_by = "sample_type",
    label = NULL,
    bar_outline_colour = NA
  ) +
  coord_flip() +
  labs(
    title = "Midgut-Associated Microbiota Relative Composition",
    x = NULL,
    y = "Relative abundance"
  ) +
  theme(
    plot.title = element_blank(),
    strip.text = element_text(
      #family = "mono",
      size = 16,
      face = "bold"
    ),
    legend.title = element_text(
      #family = "mono",
      size = 15,
      face = "bold"
    ),
    legend.text = element_text(
      #family = "mono",
      size = 12
    ),
    axis.title = element_text(
      #family = "mono",
      size = 14,
      face = "bold"
    ),
    axis.text.x = element_text(
      #family = "mono",
      size = 12
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

bar_ASV

ggsave(
  filename = file.path(output_dir, "ASV_relative_composition.tiff"),
  plot = bar_ASV,
  width = 10,
  height = 4,
  units = "in",
  dpi = 1200,
  compression = "lzw"
)

ggsave(
  filename = file.path(output_dir, "ASV_relative_composition.pdf"),
  plot = bar_ASV,
  width = 10,
  height = 4,
  units = "in"
)



