suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# CONFIG
clr_file <- paste0(
  "export_for_R/spearman_corr_digesta/",
  "digesta_CLR_sample_level_for_R.tsv"
)

tax_file <- paste0(
  "export_for_R/spearman_corr_digesta/",
  "digesta_CLR_taxonomy_for_R.tsv"
)

out_dir <- "export_for_R/spearman_corr_digesta"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Physiological variables
physio_cols <- c(
  "Body_Weight",
  "Plasma_Glucose",
  "Plasma_L-Lactate",
  "Plasma_D-Lactate",
  "HSI"
)


# Display labels
physio_labels <- c(
  "Body_Weight"       = "Body Weight",
  "Plasma_Glucose"    = "Plasma Glucose",
  "Plasma_L-Lactate"  = "Plasma L-Lactate",
  "Plasma_D-Lactate"  = "Plasma D-Lactate",
  "HSI"               = "HSI"
)


# Keep genus-resolved ASVs having at least one correlation:
# BH-adjusted P < 0.001
fdr_keep_asv <- 0.001


# Output files
results_long_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_results_LONG_R.tsv"
)

rho_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_rho_R.tsv"
)

p_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_raw_p_R.tsv"
)

padj_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_BH_adjusted_p_R.tsv"
)

stars_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_significance_stars_R.tsv"
)

pdf_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_heatmap_corrected.pdf"
)

tiff_file <- file.path(
  out_dir,
  "digesta_spearman_CLR_heatmap_corrected.tiff"
)



# LOAD CLR DATA AND TAXONOMY
dat <- read_tsv(
  clr_file,
  show_col_types = FALSE
)

taxonomy <- read_tsv(
  tax_file,
  show_col_types = FALSE
)


cat("\n============================================================\n")
cat("INPUT DATA\n")
cat("============================================================\n")

cat(
  "Samples:",
  nrow(dat),
  "\n"
)

cat(
  "Taxonomy rows:",
  nrow(taxonomy),
  "\n"
)



# CHECK REQUIRED COLUMNS
missing_physio <- setdiff(
  physio_cols,
  names(dat)
)

if (length(missing_physio) > 0) {
  stop(
    "Missing physiological columns: ",
    paste(missing_physio, collapse = ", ")
  )
}


if (!"asv_id" %in% names(taxonomy)) {
  stop("Taxonomy table does not contain 'asv_id'.")
}


# ASV columns are defined by taxonomy table.
# This avoids accidentally treating metadata columns as microbial features.
asv_cols <- intersect(
  taxonomy$asv_id,
  names(dat)
)


if (length(asv_cols) == 0) {
  stop("No ASV columns were found in the CLR dataframe.")
}


cat(
  "ASVs matched to CLR matrix:",
  length(asv_cols),
  "\n"
)



# USE SAME SAMPLE SET FOR ALL FIVE PHYSIOLOGICAL TRAITS
dat_corr <- dat %>%
  filter(
    if_all(
      all_of(physio_cols),
      ~ !is.na(.x)
    )
  )


cat(
  "Samples with complete physiology:",
  nrow(dat_corr),
  "\n"
)



# SPEARMAN FUNCTION
run_spearman <- function(
    x,
    y
) {
  
  keep <- complete.cases(
    x,
    y
  )
  
  x <- x[keep]
  y <- y[keep]
  
  
  # Safety checks
  if (
    length(x) < 3 ||
    length(unique(x)) < 2 ||
    length(unique(y)) < 2
  ) {
    
    return(
      tibble(
        n = length(x),
        spearman_rho = NA_real_,
        p_value = NA_real_
      )
    )
  }
  
  
  test <- suppressWarnings(
    cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE
    )
  )
  
  
  tibble(
    n = length(x),
    spearman_rho = unname(test$estimate),
    p_value = test$p.value
  )
}



# RUN ALL ASV × PHYSIOLOGY CORRELATIONS
cat("\nRunning Spearman correlations...\n")
results_long <- tidyr::crossing(
  asv_id = asv_cols,
  physiological_trait = physio_cols
) %>%
  
  rowwise() %>%
  
  mutate(
    
    test_result = list(
      
      run_spearman(
        dat_corr[[asv_id]],
        dat_corr[[physiological_trait]]
      )
      
    )
    
  ) %>%
  
  unnest(test_result) %>%
  ungroup()


cat(
  "Number of tests:",
  nrow(results_long),
  "\n"
)



# BH CORRECTION
results_long <- results_long %>%
  mutate(
    
    BH_adjusted_p = p.adjust(
      p_value,
      method = "BH"
    ),
    
    significance = case_when(
      !is.na(BH_adjusted_p) & BH_adjusted_p <= 0.001 ~ "***",
      !is.na(BH_adjusted_p) & BH_adjusted_p <= 0.01  ~ "**",
      !is.na(BH_adjusted_p) & BH_adjusted_p <= 0.05  ~ "*",
      TRUE                                            ~ ""
    )
    
  )

# ADD TAXONOMY
results_long <- results_long %>%
  left_join(
    taxonomy,
    by = "asv_id"
  )



# CREATE DISPLAY TAXONOMIC LABEL
results_long <- results_long %>%
  mutate(
    
    tax_label = case_when(
      
      !is.na(genus) &
        genus != "" ~
        paste0(
          "g__",
          genus
        ),
      
      !is.na(family) &
        family != "" ~
        paste0(
          "f__",
          family
        ),
      
      TRUE ~ taxonomy
      
    )
    
  )



# EXPORT COMPLETE LONG TABLE
write_tsv(
  results_long,
  results_long_file
)

# CREATE COMPLETE MATRICES
rho_mat_all <- results_long %>%
  select(
    asv_id,
    physiological_trait,
    spearman_rho
  ) %>%
  pivot_wider(
    names_from = physiological_trait,
    values_from = spearman_rho
  )

p_mat_all <- results_long %>%
  select(
    asv_id,
    physiological_trait,
    p_value
  ) %>%
  pivot_wider(
    names_from = physiological_trait,
    values_from = p_value
  )


padj_mat_all <- results_long %>%
  select(
    asv_id,
    physiological_trait,
    BH_adjusted_p
  ) %>%
  pivot_wider(
    names_from = physiological_trait,
    values_from = BH_adjusted_p
  )


stars_mat_all <- results_long %>%
  select(
    asv_id,
    physiological_trait,
    significance
  ) %>%
  pivot_wider(
    names_from = physiological_trait,
    values_from = significance
  )


# Export complete matrices
write_tsv(
  rho_mat_all,
  rho_file
)

write_tsv(
  p_mat_all,
  p_file
)

write_tsv(
  padj_mat_all,
  padj_file
)

write_tsv(
  stars_mat_all,
  stars_file
)



# SELECT ASVs FOR THE HEATMAP
# genus-resolved ASVs only
# retain an ASV if AT LEAST ONE physiology association has BH-adjusted P < 0.001
asv_keep <- results_long %>%
  
  filter(
    !is.na(genus),
    genus != ""
  ) %>%
  
  group_by(
    asv_id
  ) %>%
  
  summarise(
    keep = any(
      BH_adjusted_p < fdr_keep_asv,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  
  filter(
    keep
  ) %>%
  
  pull(
    asv_id
  )


cat(
  "\nGenus-resolved ASVs retained for heatmap:",
  length(asv_keep),
  "\n"
)


if (length(asv_keep) == 0) {
  stop(
    "No genus-resolved ASVs passed FDR < ",
    fdr_keep_asv,
    "."
  )
}



# PREPARE LABELS
label_df <- results_long %>%
  
  filter(
    asv_id %in% asv_keep
  ) %>%
  
  distinct(
    asv_id,
    genus,
    family,
    taxonomy,
    tax_label
  ) %>%
  
  mutate(
    
    # Shorten only for display
    tax_label_plot = str_replace(
      tax_label,
      fixed(
        "g__Burkholderia-Caballeronia-Paraburkholderia"
      ),
      "g__B-C-P"
    )
    
  ) %>%
  
  # Count how many ASVs share each displayed taxonomic label
  add_count(
    tax_label_plot,
    name = "n_same_taxon"
  ) %>%
  
  mutate(
    
    plot_label = if_else(
      n_same_taxon > 1,
      paste0(
        asv_id,
        " | ",
        tax_label_plot
      ),
      tax_label_plot
    )
    
  ) %>%
  
  select(
    -n_same_taxon
  )


# Check labels
print(
  label_df %>%
    select(
      asv_id,
      tax_label_plot,
      plot_label
    ),
  n = Inf
)


# Safety check: every heatmap row label must be unique
if (anyDuplicated(label_df$plot_label) > 0) {
  stop("Duplicated heatmap row labels remain.")
}

# BUILD HEATMAP RHO MATRIX
mat_rho <- results_long %>%
  
  filter(
    asv_id %in% asv_keep
  ) %>%
  
  select(
    asv_id,
    physiological_trait,
    spearman_rho
  ) %>%
  
  pivot_wider(
    names_from = physiological_trait,
    values_from = spearman_rho
  ) %>%
  
  left_join(
    label_df %>%
      select(
        asv_id,
        plot_label
      ),
    by = "asv_id"
  ) %>%
  
  select(
    plot_label,
    all_of(physio_cols)
  ) %>%
  
  column_to_rownames(
    "plot_label"
  ) %>%
  
  as.matrix()



# BUILD SIGNIFICANCE MATRIX
mat_star <- results_long %>%
  
  filter(
    asv_id %in% asv_keep
  ) %>%
  
  select(
    asv_id,
    physiological_trait,
    significance
  ) %>%
  
  pivot_wider(
    names_from = physiological_trait,
    values_from = significance,
    values_fill = ""
  ) %>%
  
  left_join(
    label_df %>%
      select(
        asv_id,
        plot_label
      ),
    by = "asv_id"
  ) %>%
  
  select(
    plot_label,
    all_of(physio_cols)
  ) %>%
  
  column_to_rownames(
    "plot_label"
  ) %>%
  
  as.matrix()



# PHYSIOLOGICAL COLUMN ORDER
mat_rho <- mat_rho[
  ,
  physio_cols,
  drop = FALSE
]

mat_star <- mat_star[
  ,
  physio_cols,
  drop = FALSE
]


# Neutral display if any correlation could not be calculated
mat_rho[
  is.na(mat_rho)
] <- 0

mat_star[
  is.na(mat_star)
] <- ""


# Rename columns for display only
colnames(mat_rho) <- unname(
  physio_labels[
    colnames(mat_rho)
  ]
)

colnames(mat_star) <- unname(
  physio_labels[
    physio_cols
  ]
)

# HEATMAP COLOUR SCALE
col_fun <- colorRamp2(
  breaks = c(
    -1,
    -0.5,
    0,
    0.5,
    1
  ),
  colors = c(
    "#2166AC",
    "#67A9CF",
    "white",
    "#EF8A62",
    "#B2182B"
  )
)



# HEATMAP
n_asv <- nrow(
  mat_rho
)

pdf_height <- max(
  7,
  0.35 * n_asv + 3
)

tiff_height <- max(
  5,
  0.28 * n_asv + 2
)


ht <- Heatmap(
  mat_rho,
  name = "Spearman \u03c1",
  col = col_fun,
  # Clustering
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  show_row_dend = TRUE,
  row_dend_side = "left",
  row_dend_width = unit(
    18,
    "mm"
  ),
  
  show_column_dend = FALSE,
  # Labels
  row_names_side = "left",
  row_names_max_width = unit(
    95,
    "mm"
  ),
  row_names_gp = gpar(
    fontsize = 11
  ),
  column_names_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  # Significance stars
  cell_fun = function(
    j,
    i,
    x,
    y,
    width,
    height,
    fill
  ) {
    
    star <- mat_star[
      i,
      j
    ]
    
    if (
      !is.na(star) &&
      nzchar(star)
    ) {
      
      grid.text(
        
        star,
        
        x = x,
        y = y,
        
        gp = gpar(
          fontsize = 14,
          fontface = "bold",
          col = "black"
        )
        
      )
      
    }
  },
  # Legend
  heatmap_legend_param = list(
    
    direction = "horizontal",
    
    title_gp = gpar(
      fontsize = 12,
      fontface = "bold"
    ),
    
    labels_gp = gpar(
      fontsize = 11
    ),
    
    legend_width = unit(
      9,
      "cm"
    ),
    
    grid_height = unit(
      5,
      "mm"
    )
    
  )
)

# DISPLAY
draw(
  ht,
  heatmap_legend_side = "bottom",
  padding = unit(
    c(
      4,
      20,
      4,
      20
    ),
    "mm"
  )
)



# EXPORT PDF
pdf(
  pdf_file,
  width = 8.5,
  height = pdf_height,
  useDingbats = FALSE
)

draw(
  ht,
  heatmap_legend_side = "bottom",
  padding = unit(
    c(
      4,
      20,
      4,
      20
    ),
    "mm"
  )
)

dev.off()

# EXPORT TIFF
tiff(
  tiff_file,
  width = 8.5,
  height = tiff_height,
  units = "in",
  res = 1200,
  compression = "lzw"
)

draw(
  ht,
  heatmap_legend_side = "bottom",
  padding = unit(
    c(
      4,
      20,
      4,
      20
    ),
    "mm"
  )
)

dev.off()

# PRINT MOST SIGNIFICANT ASSOCIATIONS


cat("\nTop associations:\n")

results_long %>%
  arrange(
    BH_adjusted_p
  ) %>%
  select(
    asv_id,
    genus,
    family,
    physiological_trait,
    n,
    spearman_rho,
    p_value,
    BH_adjusted_p,
    significance
  ) %>%
  print(
    n = 30
  )