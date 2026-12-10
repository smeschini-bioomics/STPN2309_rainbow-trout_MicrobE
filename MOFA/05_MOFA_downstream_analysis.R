suppressPackageStartupMessages({
  library(MOFA2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

set.seed(42)
model_file <- "mofa_models/K25_rs87654.hdf5"
string_terms_file <- "110079946.protein.enrichment.terms.v12.0.txt"
out_dir <- "mofa_results_K25_factor3"
fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
rds_dir <- file.path(out_dir, "rds")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(model_file), file.exists(string_terms_file))
factor_id <- 3L
N_FACTORS <- 10L
cols2diet <- c(NC = "#44a7c4", HC = "#f99943")
loading_colors <- c("-" = "#1f4e79", "+" = "#8b0000")

# Load MOFA model
model <- load_model(
  model_file,
  load_interpol_Z = FALSE,
  sort_factors = TRUE,
  verbose = TRUE
)

message("Loaded model: ", model_file)

# Preview every exported plot in the active graphics device before saving.
save_plot <- function(plot, filename, width, height, dpi = 1200) {
  transparent <- theme(plot.background = element_rect(fill = NA, colour = NA),
                       panel.background = element_rect(fill = NA, colour = NA),
                       legend.background = element_rect(fill = NA, colour = NA),
                       legend.key = element_rect(fill = NA, colour = NA))
  plot <- if (inherits(plot, "patchwork")) plot & transparent else plot + transparent
  message("Plot: ", filename)
  print(plot)
  ggsave(file.path(fig_dir, paste0(filename, ".pdf")), plot,
         width = width, height = height, device = "pdf", bg = "transparent")
  ggsave(file.path(fig_dir, paste0(filename, ".tiff")), plot,
         width = width, height = height, dpi = dpi, compression = "lzw", bg = "transparent")
}

# MOFA heatmaps and correlation plots are pheatmap objects.
save_heatmap <- function(plot, filename, width, height) {
  message("Plot: ", filename)
  grid::grid.newpage()
  grid::grid.draw(plot$gtable)
  ggsave(file.path(fig_dir, paste0(filename, ".pdf")), plot$gtable,
         width = width, height = height, device = "pdf")
}

# Prepare protein identifiers
clean_protein_id <- function(x) {
  x |>
    stringr::str_remove("^Midgut_") |>
    stringr::str_remove("^MidGut_") |>
    stringr::str_remove("^Liver_") |>
    stringr::str_remove("^STRG0A55HWH\\.") |>
    stringr::str_remove(";.*$")
}


write.csv(
  data.frame(view = views_names(model)),
  file.path(tab_dir, "mofa_view_names.csv"),
  row.names = FALSE
)

# Clean sample metadata
md <- samples_metadata(model)

md <- md |>
  dplyr::rename(
    `5-hmC` = X5.hmC,
    `5-mC` = X5.mC,
    `Unmodified C` = C,
    `Temporal Phase` = phase,
    `Diet x Temporal Phase` = diet_phase,
    `Body Weight` = body_weight,
    `Plasma Glucose` = plasma_glucose,
    `Plasma L-Lactate` = plasma_LLactate,
    `Plasma D-Lactate` = plasma_DLactate,
    Diet = diet,
    Day = day_categ
  ) |>
  dplyr::mutate(
    Day = paste(
      "Day",
      as.numeric(gsub("day_", "", Day))
    ),
    Day = factor(
      Day,
      levels = c(
        "Day 1",
        "Day 2",
        "Day 3",
        "Day 4",
        "Day 10",
        "Day 15",
        "Day 22"
      )
    ),
    
    Diet = factor(
      Diet,
      levels = c("NC", "HC")
    ),
    
    `Temporal Phase` = stringr::str_to_title(
      as.character(`Temporal Phase`)
    ),
    `Temporal Phase` = factor(
      `Temporal Phase`,
      levels = c("Early", "Late")
    ),
    
    `Diet x Temporal Phase` = paste(
      Diet,
      `Temporal Phase`,
      sep = " - "
    ),
    `Diet x Temporal Phase` = factor(
      `Diet x Temporal Phase`,
      levels = c(
        "NC - Early",
        "NC - Late",
        "HC - Early",
        "HC - Late"
      )
    )
  )

samples_metadata(model) <- md

write.csv(
  samples_metadata(model),
  file.path(tab_dir, "mofa_sample_metadata_cleaned.csv"),
  row.names = TRUE
)

saveRDS(
  samples_metadata(model),
  file.path(rds_dir, "mofa_sample_metadata_cleaned.rds")
)

# Global model overview (first 10 factors)
view_order <- c(
  "Digesta Microbiota",
  "Mucus Microbiota",
  "Midgut hPTMs",
  "Midgut Proteome",
  "Liver hPTMs",
  "Liver Proteome"
)

stopifnot(all(view_order %in% views_names(model)))

# Sample and view information

data_long <- get_data(
  model,
  as.data.frame = TRUE
) |>
  mutate(
    view = as.character(view),
    sample = as.character(sample),
    feature = as.character(feature)
  ) |>
  filter(view %in% view_order)

# Sample order
sample_order <- samples_names(model)

if (is.list(sample_order)) {
  sample_order <- unlist(sample_order, use.names = FALSE)
}

sample_order <- unique(as.character(sample_order))

n_total_samples <- length(sample_order)

# View information
view_info <- data_long |>
  group_by(view) |>
  summarise(
    D = n_distinct(feature),
    N_view = n_distinct(sample[!is.na(value)]),
    .groups = "drop"
  ) |>
  mutate(
    view = factor(view, levels = view_order)
  ) |>
  arrange(view) |>
  mutate(
    view_label_text = paste0(
      as.character(view),
      "\nN=", N_view,
      ", D=", D
    ),
    view_label = factor(
      view_label_text,
      levels = rev(view_label_text)
    )
  )

print(view_info)

# Data availability

present_df <- data_long |>
  group_by(view, sample) |>
  summarise(
    present = any(!is.na(value)),
    .groups = "drop"
  )

data_overview_df <- tidyr::expand_grid(
  view = view_order,
  sample = sample_order
) |>
  left_join(
    present_df,
    by = c("view", "sample")
  ) |>
  mutate(
    present = replace_na(present, FALSE),
    sample_index = match(sample, sample_order)
  ) |>
  left_join(
    view_info |>
      mutate(view = as.character(view)) |>
      select(view, view_label, N_view, D),
    by = "view"
  ) |>
  mutate(
    status = ifelse(present, view, "Missing"),
    view_label = factor(
      view_label,
      levels = levels(view_info$view_label)
    )
  )

view_cols <- c(
  "Digesta Microbiota" = "#2ca25f",
  "Mucus Microbiota" = "#7570b3",
  "Midgut hPTMs" = "#fb8072",
  "Midgut Proteome" = "#1f78b4",
  "Liver hPTMs" = "#e66101",
  "Liver Proteome" = "#ffd92f",
  "Missing" = "grey80"
)

# Variance explained

r2 <- model@cache$variance_explained$r2_per_factor[[1]]

r2_total <- model@cache$variance_explained$r2_total[[1]]

stopifnot(
  all(view_order %in% colnames(r2)),
  all(view_order %in% names(r2_total))
)

factors_to_plot <- rownames(r2)[
  seq_len(min(N_FACTORS, nrow(r2)))
]

if (is.null(factors_to_plot)) {
  factors_to_plot <- paste0(
    "Factor",
    seq_len(min(N_FACTORS, nrow(r2)))
  )
  rownames(r2) <- paste0("Factor", seq_len(nrow(r2)))
}

# Total R2 by view
r2_total_df <- enframe(
  r2_total,
  name = "view",
  value = "r2_total"
) |>
  filter(view %in% view_order) |>
  left_join(
    view_info |>
      mutate(view = as.character(view)) |>
      select(view, view_label),
    by = "view"
  ) |>
  mutate(
    view_label = factor(
      view_label,
      levels = levels(view_info$view_label)
    )
  )

# Factor-wise R2 by view
r2_heatmap_df <- as.data.frame(
  r2[factors_to_plot, view_order, drop = FALSE]
) |>
  rownames_to_column("factor") |>
  pivot_longer(
    cols = -factor,
    names_to = "view",
    values_to = "r2"
  ) |>
  left_join(
    view_info |>
      mutate(view = as.character(view)) |>
      select(view, view_label),
    by = "view"
  ) |>
  mutate(
    factor = factor(
      factor,
      levels = factors_to_plot
    ),
    view_label = factor(
      view_label,
      levels = levels(view_info$view_label)
    )
  )

# Sum of view-specific R2 per factor
r2_total_factor <- rowSums(
  r2[factors_to_plot, view_order, drop = FALSE],
  na.rm = TRUE
) |>
  enframe(
    name = "factor",
    value = "total_r2"
  ) |>
  mutate(
    factor = factor(
      factor,
      levels = factors_to_plot
    )
  )

cat("\nTotal R2 by view:\n")
print(r2_total_df)

cat("\nSum of view-specific R2 by factor:\n")
print(r2_total_factor)

# Shared plot settings

BASE_SIZE <- 16

TAG_SIZE <- 26

# Shared vertical spacing for panels A, B and C
TOP_MARGIN <- 25

# Shared x-axis scale for heatmap and factor bars
factor_x_scale <- scale_x_discrete(
  limits = factors_to_plot,
  drop = FALSE,
  expand = expansion(add = 0.5)
)

# Panel A — data availability

pA <- ggplot(
  data_overview_df,
  aes(
    x = sample_index,
    y = view_label,
    fill = status
  )
) +
  geom_tile(
    width = 1,
    height = 0.95
  ) +
  scale_fill_manual(
    values = view_cols,
    guide = "none"
  ) +
  annotate(
    "text",
    x = n_total_samples / 2,
    y = length(view_order) + 0.65,
    label = paste0("N=", n_total_samples),
    fontface = "bold",
    size = 5
  ) +
  coord_cartesian(clip = "off") +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = BASE_SIZE) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(TOP_MARGIN, 5, 5, 5)
  )

# Panel B — total variance explained per view

pB <- ggplot(
  r2_total_df,
  aes(
    x = r2_total,
    y = view_label
  )
) +
  geom_col(
    fill = "#00627d",
    colour = "black",
    linewidth = 0.35,
    width = 0.75
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = expression(R^2~"(%)"),
    y = NULL
  ) +
  theme_classic(base_size = BASE_SIZE) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    
    axis.text.x = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    ),
    plot.margin = margin(TOP_MARGIN, 5, 5, 5)
  )

# Panel C — factor-wise R2 heatmap

pC <- ggplot(
  r2_heatmap_df,
  aes(
    x = factor,
    y = view_label,
    fill = r2
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(label = sprintf("%.1f", r2)),
    size = 5,
    colour = "black"
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#00627d",
    name = expression(R^2~"(%)")
  ) +
  factor_x_scale +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = BASE_SIZE) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    legend.position = "none",
    plot.margin = margin(TOP_MARGIN, 5, 0, 5)
  )

pC <- pC +
  theme(
    axis.text.x = element_text(
      size = 12,
      colour = "black"
    ),
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 14),
    plot.margin = margin(0, 5, 5, 5)
  )
# Panel D — sum of view-specific R2 by factor

pD <- ggplot(
  r2_total_factor,
  aes(x = factor, y = total_r2)
) +
  geom_col(
    fill = "#00627d",
    colour = "black",
    linewidth = 0.35,
    width = 0.8
  ) +
  geom_text(
    aes(label = sprintf("%.1f", total_r2)),
    vjust = -0.5,
    size = 5
  ) +
  factor_x_scale +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    x = NULL,
    y = expression(Sum~R^2~"(%)")
  ) +
  theme_classic(base_size = BASE_SIZE) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    
    plot.margin = margin(5, 5, 0, 5)
  )
# Composite figure without tags

print(pA)
print(pB)
print(pC)
print(pD)

p_top <- plot_spacer() + plot_spacer() + pD +
  plot_layout(widths = c(1.25, 0.9, 2.5))

p_bottom <- pA + pB + pC +
  plot_layout(widths = c(1.25, 0.9, 2.5))

fig_mofa_ABCD <- p_top / p_bottom +
  plot_layout(heights = c(1, 2.5))

save_plot(
  fig_mofa_ABCD,
  filename = "MOFA_overview",
  width = 16,
  height = 8
)

# Factor–host trait associations (first 10 factors)

covariates <- c(
  "Body Weight",
  "Plasma Glucose",
  "HSI",
  "Plasma L-Lactate",
  "Plasma D-Lactate"
)

# Extract correlation coefficients
R <- correlate_factors_with_covariates(
  model,
  factors = 1:10,
  covariates = covariates,
  transpose = FALSE,
  return_data = TRUE,
  plot = "r"
)

# Extract -log10 adjusted p-values
P <- correlate_factors_with_covariates(
  model,
  factors = 1:10,
  covariates = covariates,
  transpose = FALSE,
  return_data = TRUE,
  alpha = 0.001,
  plot = "log_pval"
)

# Retain correlations with |r| >= 0.4
R[abs(R) < 0.4] <- NA

# Correlation plot
plot_corr <- function() {
  
  cp <- corrplot::corrplot(
    R,
    method = "pie",
    is.corr = TRUE,
    order = "original",
    title = "",
    bg = "grey",
    outline = TRUE,
    tl.col = "black",
    tl.cex = 1.8,
    tl.srt = 90,
    col.lim = c(-1, 1),
    na.label = " ",
    mar = c(0, 0, 0, 0)
  )
  
  # Identify significant correlations
  pos <- cp$corrPos
  
  p_log <- P[cbind(
    match(pos$yName, rownames(P)),
    match(pos$xName, colnames(P))
  )]
  
  r_value <- R[cbind(
    match(pos$yName, rownames(R)),
    match(pos$xName, colnames(R))
  )]
  
  # FDR < 0.001 corresponds to -log10(FDR) > 3
  sig <- which(
    !is.na(r_value) &
      !is.na(p_log) &
      p_log > 3
  )
  
  text(
    x = pos$x[sig],
    y = pos$y[sig],
    labels = "***",
    col = "black",
    cex = 2,
    font = 2
  )
}

plot_corr()

pdf(
  file.path(fig_dir, "factor_covariate_correlations_r.pdf"),
  width = 5.5,
  height = 7
)

plot_corr()
dev.off()

tiff(
  file.path(fig_dir, "factor_covariate_correlations_r.tiff"),
  width = 5.5,
  height = 7,
  units = "in",
  res = 1200,
  compression = "lzw"
)

plot_corr()
dev.off()


# Factor 2 versus Factor 3

p_f2_f3 <- plot_factors(
  model,
  factors = c(2, 3),
  color_by = "Diet",
  shape_by = "Temporal Phase",
  dot_size = 4
) +
  scale_color_manual(values = cols2diet, name = "Diet") +
  scale_fill_manual(values = cols2diet, name = "Diet") +
  theme_bw(base_size = 18) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      colour = "grey50",
      linewidth = 0.6
    ),
    strip.text = element_text(size = 18, colour = "black"),
    axis.text = element_text(size = 16, colour = "black"),
    axis.title = element_text(size = 20),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.key.size = unit(0.5, "cm"),
    panel.grid = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.7,
    colour = "black"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.7,
    colour = "black"
  ) +
  geom_density_2d(
    aes(color = color_by),
    linewidth = 0.5,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  guides(
    shape = guide_legend(title = NULL),
    color = guide_legend(title = NULL)
  )

print(p_f2_f3)

save_plot(
  p_f2_f3,
  filename = "F2_F3",
  width = 6,
  height = 4
)

# Factor scores by sampling day
factor_day_theme <- theme_bw(base_size = 18) +
  theme(
    strip.background = element_rect(
      fill = "grey85",
      colour = "grey50",
      linewidth = 0.6
    ),
    strip.text = element_text(size = 12, colour = "black"),
    axis.text.x = element_text(size = 14, angle = 90),
    axis.title.y = element_text(size = 20),
    axis.title.x = element_blank(),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.key.size = unit(0.5, "cm"),
    panel.grid = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

p_factor3_day <- plot_factor(
  model,
  factors = 3,
  group_by = "Day",
  color_by = "Diet",
  add_dots = TRUE,
  dot_size = 4,
  dot_alpha = 0.8,
  add_violin = FALSE,
  add_boxplot = FALSE,
  show_missing = FALSE,
  scale = TRUE,
  dodge = FALSE,
  legend = TRUE,
  rasterize = FALSE
) +
  scale_color_manual(values = cols2diet) +
  scale_fill_manual(values = cols2diet) +
  factor_day_theme

save_plot(p_factor3_day, "Factor3_scores_by_day", 7, 4)


# Feature-loading plots — microbiota and histone PTMs

loading_colors <- c(
  "-" = "#1f4e79",
  "+" = "#8b0000"
)

plot_loadings <- function(view) {
  
  df <- plot_top_weights(
    model,
    view = view,
    factors = 3,
    scale = TRUE,
    nfeatures = 10
  )$data |>
    mutate(
      weight = abs(value),
      sign = as.character(sign),
      label = gsub(
        "^Digesta_g__|^Mucus_g__|^Midgut_|^MidGut_|^Liver_",
        "",
        feature
      ),
      label = gsub(
        "Burkholderia-Caballeronia-Paraburkholderia",
        "B.-C.-P.",
        label,
        fixed = TRUE
      )
    ) |>
    filter(
      is.finite(weight),
      sign %in% c("+", "-")
    ) |>
    arrange(desc(weight)) |>
    slice_head(n = 10) |>
    mutate(
      label = make.unique(label),
      label = factor(label, levels = rev(label))
    )
  
  ggplot(df, aes(x = weight, y = label)) +
    geom_segment(
      aes(
        x = 0,
        xend = weight,
        yend = label,
        colour = sign
      ),
      linewidth = 1.5,
      lineend = "round"
    ) +
    geom_point(
      aes(colour = sign),
      size = 5
    ) +
    geom_text(
      aes(
        x = 1.08,
        label = sign,
        colour = sign
      ),
      size = 5,
      fontface = "bold",
      hjust = 0.5
    ) +
    scale_colour_manual(
      values = loading_colors,
      guide = "none"
    ) +
    scale_x_continuous(
      breaks = seq(0, 1, 0.25),
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      clip = "off"
    ) +
    labs(
      x = "Absolute loading on Factor 3",
      y = NULL
    ) +
    theme_classic(base_size = 13) +
    theme(
      axis.text.x = element_text(
        size = 14,
        colour = "black"
      ),
      axis.text.y = element_text(
        size = 12,
        colour = "black"
      ),
      axis.title.x = element_text(
        size = 14,
        colour = "black",
        margin = margin(t = 8)
      ),
      axis.line = element_line(
        colour = "black",
        linewidth = 0.6
      ),
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.5
      ),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.margin = margin(5, 40, 5, 5)
    )
}


# Digesta microbiota

p_f3_digesta <- plot_loadings("Digesta Microbiota")

print(p_f3_digesta)

save_plot(
  p_f3_digesta,
  "Factor3_Digesta",
  width = 6,
  height = 4
)


# Mucus microbiota

p_f3_mucus <- plot_loadings("Mucus Microbiota")

print(p_f3_mucus)

save_plot(
  p_f3_mucus,
  "Factor3_Mucus",
  width = 6,
  height = 4
)


# Midgut histone PTMs

p_f3_hptm_midgut <- plot_loadings("Midgut hPTMs")

print(p_f3_hptm_midgut)

save_plot(
  p_f3_hptm_midgut,
  "Factor3_Midgut_hPTMs",
  width = 6,
  height = 4
)


# Liver histone PTMs

p_f3_hptm_liver <- plot_loadings("Liver hPTMs")

print(p_f3_hptm_liver)

save_plot(
  p_f3_hptm_liver,
  "Factor3_Liver_hPTMs",
  width = 6,
  height = 4
)


# Export feature-loading data

top_weight_data <- list(
  digesta = p_f3_digesta$data,
  mucus = p_f3_mucus$data,
  midgut_hPTM = p_f3_hptm_midgut$data,
  liver_hPTM = p_f3_hptm_liver$data
)

saveRDS(
  top_weight_data,
  file.path(rds_dir, "Factor3_top_weight_data.rds")
)


# Proteome interpretation: GO Biological Process enrichment
# STRING enrichment annotations
stopifnot(file.exists(string_terms_file))

ann <- read_tsv(
  string_terms_file,
  comment = "#",
  col_names = c(
    "string_protein_id",
    "category",
    "term",
    "description"
  ),
  show_col_types = FALSE
) |>
  mutate(
    protein_id = sub("^[^.]+\\.", "", string_protein_id)
  )

ann_bp <- ann |>
  filter(category == "Biological Process (Gene Ontology)")

t2g_bp <- ann_bp |>
  transmute(term = term, gene = protein_id) |>
  distinct()

t2n_bp <- ann_bp |>
  select(term, name = description) |>
  distinct()

# Gene-set matrices
make_gs_matrix_named <- function(t2g, t2n, model_genes_raw) {
  feature_map <- tibble::tibble(
    gene = clean_protein_id(model_genes_raw),
    model_feature = model_genes_raw
  )

  out <- t2g |>
    inner_join(t2n, by = "term") |>
    mutate(
      label = paste(term, name, sep = ": ")
    ) |>
    inner_join(feature_map, by = "gene") |>
    distinct(label, model_feature) |>
    mutate(value = 1L) |>
    tidyr::pivot_wider(
      names_from = model_feature,
      values_from = value,
      values_fill = 0
    ) |>
    as.data.frame()

  rownames(out) <- out$label
  out$label <- NULL

  as.matrix(out)
}

prot_feats_midgut_raw <- features_names(model)[["Midgut Proteome"]]
prot_feats_liver_raw <- features_names(model)[["Liver Proteome"]]

gs_bp_mat_midgut <- make_gs_matrix_named(
  t2g_bp,
  t2n_bp,
  prot_feats_midgut_raw
)

gs_bp_mat_liver <- make_gs_matrix_named(
  t2g_bp,
  t2n_bp,
  prot_feats_liver_raw
)

# GO BP enrichment
res_bp_pos_midgut <- run_enrichment(
  model,
  view = "Midgut Proteome",
  factors = 1:3,
  p.adj.method = "BH",
  min.size = 10,
  verbose = TRUE,
  set.statistic = "rank.sum",
  feature.sets = gs_bp_mat_midgut,
  sign = "positive",
  statistical.test = "parametric"
)

res_bp_neg_midgut <- run_enrichment(
  model,
  view = "Midgut Proteome",
  factors = 1:3,
  p.adj.method = "BH",
  min.size = 10,
  verbose = TRUE,
  set.statistic = "rank.sum",
  feature.sets = gs_bp_mat_midgut,
  sign = "negative",
  statistical.test = "parametric"
)

res_bp_pos_liver <- run_enrichment(
  model,
  view = "Liver Proteome",
  factors = 1:3,
  p.adj.method = "BH",
  min.size = 10,
  verbose = TRUE,
  set.statistic = "rank.sum",
  feature.sets = gs_bp_mat_liver,
  sign = "positive",
  statistical.test = "parametric"
)

res_bp_neg_liver <- run_enrichment(
  model,
  view = "Liver Proteome",
  factors = 1:3,
  p.adj.method = "BH",
  min.size = 10,
  verbose = TRUE,
  set.statistic = "rank.sum",
  feature.sets = gs_bp_mat_liver,
  sign = "negative",
  statistical.test = "parametric"
)

gsea_results <- list(
  GO_BP = list(
    midgut_positive = res_bp_pos_midgut,
    midgut_negative = res_bp_neg_midgut,
    liver_positive = res_bp_pos_liver,
    liver_negative = res_bp_neg_liver
  )
)

saveRDS(
  gsea_results,
  file.path(rds_dir, "MOFA_GSEA_results_GO_BP_Factor3.rds")
)

# GSEA plots
p_bp_pos_midgut <- plot_enrichment(
  res_bp_pos_midgut,
  factor = factor_id,
  text_size = 1.5,
  dot_size = 5,
  alpha = 0.1,
  max.pathways = 5
)

p_bp_neg_midgut <- plot_enrichment(
  res_bp_neg_midgut,
  factor = factor_id,
  text_size = 1.5,
  dot_size = 5,
  alpha = 0.1,
  max.pathways = 5
)

p_bp_pos_liver <- plot_enrichment(
  res_bp_pos_liver,
  factor = factor_id,
  text_size = 1.5,
  dot_size = 5,
  alpha = 0.1,
  max.pathways = 5
)

p_bp_neg_liver <- plot_enrichment(
  res_bp_neg_liver,
  factor = factor_id,
  text_size = 1.5,
  dot_size = 5,
  alpha = 0.1,
  max.pathways = 5
)

saveRDS(
  list(
    midgut_positive = p_bp_pos_midgut$data,
    midgut_negative = p_bp_neg_midgut$data,
    liver_positive = p_bp_pos_liver$data,
    liver_negative = p_bp_neg_liver$data
  ),
  file.path(
    rds_dir,
    paste0(
      "MOFA_GSEA_plot_data_GO_BP_",
      "Factor3",
      ".rds"
    )
  )
)

# MOFA's default enrichment plots supply the pathway data for the custom plots.
# Only the custom combined positive/negative plots are exported.
plot_factor3_gsea <- function(
    df_positive,
    df_negative,
    text_size = 12,
    point_size = 6,
    line_width = 1.2,
    sign_size = 5,
    sign_gap = 0.12
) {
  
  df <- bind_rows(
    df_positive %>%
      transmute(
        pathway = pathway,
        logp = abs(logp),
        sign = "+"
      ),
    df_negative %>%
      transmute(
        pathway = pathway,
        logp = abs(logp),
        sign = "-"
      )
  ) %>%
    mutate(
      pathway_clean = gsub("^GO:[0-9]+: ", "", pathway),
      pathway_clean = stringr::str_trunc(pathway_clean, 60)
    ) %>%
    arrange(logp) %>%
    mutate(
      pathway_label = make.unique(pathway_clean),
      pathway_label = factor(
        pathway_label,
        levels = unique(pathway_label)
      )
    )
  
  df <- filter(df, is.finite(logp))
  if (nrow(df) == 0) {
    return(ggplot() + annotate("text", x = 0, y = 0, label = "No enriched pathways to display") + theme_void())
  }
  sign_x <- max(1, max(df$logp)) * (1 + sign_gap)
  
  ggplot(df, aes(x = logp, y = pathway_label)) +
    
    geom_segment(
      aes(
        x = 0,
        xend = logp,
        yend = pathway_label,
        colour = sign
      ),
      linewidth = line_width
    ) +
    
    geom_point(
      aes(colour = sign),
      size = point_size
    ) +
    
    geom_text(
      aes(
        x = sign_x,
        label = sign,
        colour = sign
      ),
      size = sign_size,
      fontface = "bold"
    ) +
    
    scale_colour_manual(
      values = c(
        "-" = "#1f4e79",
        "+" = "#8b0000"
      ),
      guide = "none"
    ) +
    
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.20))
    ) +
    
    labs(
      x = expression(-log[10] * "(adjusted p-value)"),
      y = NULL
    ) +
    
    theme_bw(base_size = 14) +
    
    theme(
      axis.text.y = element_text(
        size = text_size,
        colour = "black"
      ),
      axis.text.x = element_text(
        size = 14,
        colour = "black"
      ),
      axis.title.x = element_text(
        size = 14,
        colour = "black"
      ),
      legend.position = "none",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_blank()
    )
}

p_f3_gsea_midgut <- plot_factor3_gsea(p_bp_pos_midgut$data, p_bp_neg_midgut$data,
  point_size = 5, line_width = 1.5, sign_size = 5, sign_gap = 0.08)
save_plot(p_f3_gsea_midgut, "Factor3_Midgut_GSEA", 7, 4)
p_f3_gsea_liver <- plot_factor3_gsea(p_bp_pos_liver$data, p_bp_neg_liver$data,
  point_size = 5, line_width = 1.5, sign_size = 5, sign_gap = 0.08)
save_plot(p_f3_gsea_liver, "Factor3_Liver_GSEA", 7, 4)

# Combined Factor 3 figure (no panel letters)
p_factor3_composite <- ((p_f3_digesta | p_f3_mucus) /
                       (p_f3_hptm_midgut | p_f3_gsea_midgut) /
                       (p_f3_hptm_liver | p_f3_gsea_liver)) +
  plot_layout(widths = c(1, 1), heights = c(1, 1, 1)) &
  theme(legend.position = "none", axis.text.y = element_text(size = 16, colour = "black"))
save_plot(p_factor3_composite, "Factor3_Composite_2col_3row", 14, 13)
saveRDS(list(Digesta = p_f3_digesta, Mucus = p_f3_mucus,
             Midgut_hPTMs = p_f3_hptm_midgut, Liver_hPTMs = p_f3_hptm_liver,
             Midgut_GSEA = p_f3_gsea_midgut, Liver_GSEA = p_f3_gsea_liver,
             Composite = p_factor3_composite),
        file.path(rds_dir, "Factor3_custom_plot_objects.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Analysis completed: ", out_dir)
