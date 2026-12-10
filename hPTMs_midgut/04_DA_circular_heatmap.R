
# CIRCULAR HEATMAP

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
})

# Output directory
summary_dir <- paste0(
  "selected_Gaussian_Student_t_variance_tank",
  "/summary_tables"
)

# Load previously calculated contrasts
contrast_df <- readr::read_csv(
  file.path(
    summary_dir,
    "all_features_selected_HC_minus_NC_by_day.csv"
  ),
  show_col_types = FALSE
)

# Preserve original PTM names
normalize_ptm <- function(x) {
  trimws(as.character(x))
}

# Verify the data
stopifnot(
  all(c(
    "feature", "day_categ", "contrast",
    "estimate", "FDR"
  ) %in% names(contrast_df))
)

cat("Contrasts loaded:", nrow(contrast_df), "\n")
cat("PTMs:", n_distinct(contrast_df$feature), "\n")





# CIRCULAR HEATMAP

# PREPARE DATA
day_order <- c(1, 2, 3, 4, 10, 15, 22)
circular_df <- contrast_df %>%
  filter(contrast == "HC - NC") %>%
  mutate(
    feature = normalize_ptm(as.character(feature)),
    
    day = as.numeric(
      str_remove(as.character(day_categ), "^day_")
    ),
    
    histone = case_when(
      str_starts(feature, "H3") ~ "H3",
      str_starts(feature, "H4") ~ "H4",
      TRUE ~ NA_character_
    ),
    
    residue = as.numeric(
      str_extract(feature, "(?<=[KR])[0-9]+")
    ),
    
    domain = case_when(
      histone == "H3" & residue < 43  ~ "N-terminal tail",
      histone == "H3" & residue >= 43 ~ "Globular domain",
      histone == "H4" & residue <= 23 ~ "N-terminal tail",
      histone == "H4" & residue > 23  ~ "Globular domain",
      TRUE ~ NA_character_
    ),
    
    sector = paste(histone, domain, sep = " | "),
    
    fdr_label = case_when(
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE ~ ""
    )
  ) %>%
  filter(
    day %in% day_order,
    !is.na(feature),
    !is.na(histone),
    !is.na(domain)
  )

stopifnot(
  !anyNA(circular_df$estimate),
  !anyNA(circular_df$FDR),
  !anyDuplicated(circular_df[c("feature", "day")])
)

# BIOLOGICAL FEATURE ORDER
feature_info <- circular_df %>%
  distinct(
    feature,
    histone,
    residue,
    domain,
    sector
  ) %>%
  mutate(
    histone_order = match(histone, c("H3", "H4")),
    
    domain_order = match(
      domain,
      c("N-terminal tail", "Globular domain")
    )
  ) %>%
  arrange(
    histone_order,
    domain_order,
    residue,
    feature
  )

feature_order <- feature_info$feature

sector_levels <- c(
  "H3 | N-terminal tail",
  "H3 | Globular domain",
  "H4 | N-terminal tail",
  "H4 | Globular domain"
)

sector_split <- factor(
  feature_info$sector,
  levels = sector_levels
)

# Remove empty sectors, if any
sector_split <- droplevels(sector_split)

cat("\nCircular heatmap feature order:\n")
print(feature_info, n = Inf)

readr::write_csv(
  feature_info %>%
    select(feature, histone, residue, domain, sector),
  file.path(
    summary_dir,
    "circular_heatmap_midgut_annotations.csv"
  )
)

# HC - NC ESTIMATE MATRIX
estimate_mat <- circular_df %>%
  select(feature, day, estimate) %>%
  pivot_wider(
    names_from = day,
    values_from = estimate
  ) %>%
  column_to_rownames("feature") %>%
  as.matrix()

estimate_mat <- estimate_mat[
  feature_order,
  as.character(day_order),
  drop = FALSE
]

stopifnot(
  !anyNA(estimate_mat),
  nrow(estimate_mat) == length(feature_order),
  ncol(estimate_mat) == length(day_order)
)

# Reverse columns for correct radial display
estimate_plot_mat <- estimate_mat[
  ,
  rev(seq_len(ncol(estimate_mat))),
  drop = FALSE
]

# FDR SIGNIFICANCE MATRIX
fdr_mat <- circular_df %>%
  select(feature, day, fdr_label) %>%
  pivot_wider(
    names_from = day,
    values_from = fdr_label
  ) %>%
  column_to_rownames("feature") %>%
  as.matrix()

fdr_mat <- fdr_mat[
  feature_order,
  as.character(day_order),
  drop = FALSE
]

stopifnot(!anyNA(fdr_mat))



# HISTONE AND DOMAIN ANNOTATION MATRICES
histone_mat <- matrix(
  feature_info$histone,
  ncol = 1,
  dimnames = list(
    feature_info$feature,
    "Histone"
  )
)

domain_mat <- matrix(
  feature_info$domain,
  ncol = 1,
  dimnames = list(
    feature_info$feature,
    "Position"
  )
)

# COLOURS
# Same histone colours as previous circular heatmap
histone_col <- c(
  "H3" = "#6A51A3",
  "H4" = "#238B45"
)

domain_col <- c(
  "N-terminal tail" = "#8C510A",  # Dark brown
  "Globular domain" = "#636363"   # Slate grey
)
# Inspect effect-size distribution
cat("\nHC - NC estimates:\n")

print(
  summary(as.vector(estimate_mat))
)

print(
  quantile(
    abs(as.vector(estimate_mat)),
    probs = c(0.50, 0.75, 0.90, 0.95, 0.99, 1),
    na.rm = TRUE
  )
)

effect_cap <- 1.5

stopifnot(
  is.finite(effect_cap),
  effect_cap > 0
)

effect_col <- circlize::colorRamp2(
  c(-effect_cap, 0, effect_cap),
  c(
    "#44a7c4",
    "white",
    "#f99943"
  )
)

# LEGENDS

effect_legend <- ComplexHeatmap::Legend(
  title = "HC − NC estimate",
  col_fun = effect_col,
  direction = "horizontal",
  at = c(
    -effect_cap,
    -effect_cap / 2,
    0,
    effect_cap / 2,
    effect_cap
  ),
  labels = round(
    c(
      -effect_cap,
      -effect_cap / 2,
      0,
      effect_cap / 2,
      effect_cap
    ),
    2
  ),
  legend_width = unit(50, "mm"),
  title_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  labels_gp = gpar(fontsize = 11)
)

histone_legend <- ComplexHeatmap::Legend(
  title = "Histone",
  labels = names(histone_col),
  legend_gp = gpar(
    fill = histone_col,
    col = NA
  ),
  nrow = 1,
  grid_width = unit(6, "mm"),
  grid_height = unit(6, "mm"),
  title_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  labels_gp = gpar(fontsize = 11)
)

domain_legend <- ComplexHeatmap::Legend(
  title = "Position",
  labels = names(domain_col),
  legend_gp = gpar(
    fill = domain_col,
    col = NA
  ),
  nrow = 1,
  grid_width = unit(6, "mm"),
  grid_height = unit(6, "mm"),
  title_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  labels_gp = gpar(fontsize = 11)
)

fdr_legend <- ComplexHeatmap::Legend(
  title = "BH-adjusted FDR",
  labels = c(
    "*   FDR < 0.05",
    "**  FDR < 0.01",
    "*** FDR < 0.001"
  ),
  type = "points",
  pch = rep(NA_integer_, 3),
  title_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  labels_gp = gpar(fontsize = 11)
)

all_legends <- ComplexHeatmap::packLegend(
  effect_legend,
  histone_legend,
  domain_legend,
  fdr_legend,
  direction = "horizontal",
  max_width = unit(300, "mm"),
  column_gap = unit(8, "mm"),
  row_gap = unit(5, "mm")
)



# CIRCULAR HEATMAP FUNCTION
draw_midgut_circular_heatmap <- function() {
  
  circlize::circos.clear()
  
  # Gap between biological sectors
  n_sectors <- nlevels(sector_split)
  
  sector_gaps <- rep(3, n_sectors)
  
  sector_gaps[n_sectors] <- 14
  
  circlize::circos.par(
    start.degree = 90,
    gap.after = sector_gaps,
    cell.padding = c(0, 0, 0, 0),
    track.margin = c(0.002, 0.002),
    canvas.xlim = c(-1.65, 1.30),
    canvas.ylim = c(-1.40, 1.20),
    points.overflow.warning = FALSE
  )
  
  # MAIN EFFECT-SIZE HEATMAP
  
  circlize::circos.heatmap(
    estimate_plot_mat,
    split = sector_split,
    cluster = FALSE,
    col = effect_col,
    na.col = "grey90",
    track.height = 0.55,
    rownames.side = NULL,
    bg.border = "white",
    bg.lwd = 0.6
  )
  
  effect_track <- circlize::get.current.track.index()
  
  # PTM LABELS
  circlize::circos.track(
    track.index = effect_track,
    
    panel.fun = function(x, y) {
      
      sector_rows <- circlize::CELL_META$subset
      row_order <- circlize::CELL_META$row_order
      
      labels <- rownames(estimate_mat)[sector_rows]
      labels <- labels[row_order]
      
      positions <- seq_along(labels) - 0.5
      
      circlize::circos.text(
        x = positions,
        
        y = rep(
          circlize::CELL_META$cell.ylim[2] +
            circlize::convert_y(2.5, "mm"),
          length(labels)
        ),
        
        labels = labels,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 1.5,
        font = 2
      )
    },
    
    bg.border = NA
  )

  # FDR SIGNIFICANCE STARS

  circlize::circos.track(
    track.index = effect_track,
    
    panel.fun = function(x, y) {
      
      sector_rows <- circlize::CELL_META$subset
      row_order <- circlize::CELL_META$row_order
      
      fdr_sector <- fdr_mat[
        sector_rows,
        ,
        drop = FALSE
      ]
      
      fdr_sector <- fdr_sector[
        row_order,
        ,
        drop = FALSE
      ]
      
      # Draw stars only for significant contrasts
      sig_cells <- which(
        fdr_sector != "",
        arr.ind = TRUE
      )
      
      if (nrow(sig_cells) > 0) {
        
        for (i in seq_len(nrow(sig_cells))) {
          
          row_i <- sig_cells[i, "row"]
          col_i <- sig_cells[i, "col"]
          
          circlize::circos.text(
            x = row_i - 0.5,
            y = col_i - 0.5,
            
            labels = fdr_sector[row_i, col_i],
            
            cex = 1.5,
            font = 2,
            col = "black",
            facing = "inside",
            niceFacing = FALSE
          )
        }
      }
      
      
      # Day labels
      if (
        circlize::CELL_META$sector.numeric.index ==
        nlevels(sector_split)
      ) {
        
        circlize::circos.text(
          x = rep(
            circlize::CELL_META$cell.xlim[2],
            length(day_order)
          ) +
            circlize::convert_x(1.5, "mm"),
          
          y = seq_along(day_order) - 0.5,
          
          labels = paste("Day", day_order),
          
          facing = "inside",
          niceFacing = TRUE,
          adj = c(0, 0.5),
          cex = 1.1,
          font = 2
        )
      }
    },
    
    bg.border = NA
  )
  
  
  
  # POSITION ANNOTATION RING
  circlize::circos.heatmap(
    domain_mat,
    cluster = FALSE,
    col = domain_col,
    track.height = 0.045,
    bg.border = "white",
    bg.lwd = 0.5
  )
  
  # HISTONE ANNOTATION RING
  circlize::circos.heatmap(
    histone_mat,
    cluster = FALSE,
    col = histone_col,
    track.height = 0.045,
    bg.border = "white",
    bg.lwd = 0.5
  )
  circlize::circos.clear()
  invisible(NULL)
}



# DISPLAY
draw_midgut_circular_heatmap()



# EXPORT PDF
pdf(
  file = file.path(
    summary_dir,
    "circular_heatmap_midgut_selected_models.pdf"
  ),
  width = 13,
  height = 10,
  useDingbats = FALSE
)

draw_midgut_circular_heatmap()

dev.off()

# EXPORT TIFF
tiff(
  filename = file.path(
    summary_dir,
    "circular_heatmap_midgut_selected_models.tiff"
  ),
  width = 13,
  height = 10,
  units = "in",
  res = 1200,
  compression = "lzw"
)

draw_midgut_circular_heatmap()

dev.off()


# EXPORT LEGENDS SEPARATELY
draw_legends <- function() {
  grid::grid.newpage()
  ComplexHeatmap::draw(
    all_legends,
    x = unit(0.5, "npc"),
    y = unit(0.5, "npc"),
    just = c("center", "center")
  )
}

# PDF
pdf(
  file.path(summary_dir, "midgut_legends.pdf"),
  width = 8.5,
  height = 1,
  useDingbats = FALSE
)

draw_legends()
dev.off()

# TIFF
tiff(
  file.path(summary_dir, "midgut_legends.tiff"),
  width = 8.5,
  height = 1,
  units = "in",
  res = 1200,
  compression = "lzw"
)

draw_legends()
dev.off()