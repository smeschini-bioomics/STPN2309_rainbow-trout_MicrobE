suppressPackageStartupMessages({
 library(dplyr); library(tidyr); library(tibble); library(limma)
 library(ComplexHeatmap); library(RColorBrewer); library(grid)
 library(circlize); library(ggplot2)
})

# Settings
TISSUE <- "Liver"  # or "Midgut"
INPUT_RDS <- "05_gsva/sample_geneterms_matrix_fullnames.rds"
METADATA_TSV <- "STPN2309_metadata_all.tsv"
OUTPUT_DIR <- paste0("06_gsva_bp_heatmaps_", tolower(TISSUE), "_batch_tank")
STAT_DIR <- file.path(OUTPUT_DIR, "statistics")
FDR_MAIN <- 0.05
FDR_SUPPLEMENTARY <- if (TISSUE == "Liver") 1e-4 else 0.05
TOP_N_UP <- 5
TOP_N_DOWN <- 5
dir.create(STAT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load GSVA scores and align metadata
obj <- readRDS(INPUT_RDS)
meta_all <- read.delim(METADATA_TSV)
es_bp <- obj$es_bp
meta <- obj$metadata
samples <- colnames(es_bp)[colnames(es_bp) %in% meta$sample]
es_bp <- es_bp[, samples, drop = FALSE]
meta <- meta[match(samples, meta$sample), , drop = FALSE]

# Add known proteomics batch
batch_col <- if (TISSUE == "Liver") "trout_liver_batch" else "gut_proteome_batch"
meta$batch <- meta_all[[batch_col]][match(meta$sample, meta_all$sampleID_STPN2309)]
if (anyNA(meta$batch)) stop("Missing batch annotations")
meta$diet <- factor(meta$diet, levels = c("NC", "HC"))
meta$day_categ <- factor(meta$day_categ,
  levels = paste0("day_", c("01", "02", "03", "04", "10", "15", "22")))
meta$batch <- factor(meta$batch)
meta$rearing_tank <- factor(meta$rearing_tank)
stopifnot(identical(meta$sample, colnames(es_bp)))

# Filter GO BP terms with >30% missing values
cat("Before filtering:", nrow(es_bp), "\n")
es_bp <- es_bp[rowMeans(!is.finite(es_bp)) <= 0.30, , drop = FALSE]
cat("After filtering:", nrow(es_bp), "\n")

# GSVA score ~ Diet * Day + batch; tank as blocking effect
# design_bio is only for the batch-adjusted supplementary sample heatmap.
design_bio <- model.matrix(~ diet * day_categ, data = meta)
design <- model.matrix(~ diet * day_categ + batch, data = meta)
colnames(design) <- make.names(colnames(design))
if (qr(design)$rank != ncol(design)) stop("Design not full rank")
corfit <- duplicateCorrelation(es_bp, design = design, block = meta$rearing_tank)
cat("Consensus tank correlation:", corfit$consensus.correlation, "\n")
fit <- lmFit(es_bp, design, block = meta$rearing_tank,
             correlation = corfit$consensus.correlation)

# Match the effective GSVA set sizes to the fitted GO BP terms.
sizes_all <- GSVA::geneSetSizes(obj$es_all)
fit_terms <- rownames(fit$coefficients)

bp_map <- unique(obj$t2n_all[
  startsWith(obj$t2n_all$term_full, "BP:") &
    obj$t2n_all$term_full %in% names(sizes_all) &
    obj$t2n_all$name %in% fit_terms,
  c("term_full", "name")
])
stopifnot(!anyDuplicated(bp_map$name))

term_ids <- bp_map$term_full[match(fit_terms, bp_map$name)]
gssizes <- setNames(as.integer(sizes_all[term_ids]), fit_terms)
stopifnot(length(gssizes) == length(fit$sigma), !anyNA(gssizes))

# Match effective GSVA set sizes to the fitted GO BP terms.
bp_map <- unique(obj$t2n_all[
  startsWith(obj$t2n_all$term_full, "BP:") &
    obj$t2n_all$term_full %in% names(sizes_all),
  c("term_full", "name")
])

fit_terms <- rownames(fit$coefficients)
bp_map <- bp_map[bp_map$name %in% fit_terms, ]
stopifnot(!anyDuplicated(bp_map$name))

term_ids <- bp_map$term_full[match(fit_terms, bp_map$name)]
gssizes <- setNames(as.integer(sizes_all[term_ids]), fit_terms)
stopifnot(length(gssizes) == length(fit$sigma), !anyNA(gssizes))

cat("Fitted GO BP terms with exactly five features:", sum(gssizes == 5), "\n")

keep <- is.finite(fit$sigma)
x <- sqrt(gssizes[keep])
y <- sqrt(fit$sigma[keep])

plot(
  x, y,
  xlab = "Sqrt(gene sets sizes)",
  ylab = "Sqrt(standard deviation)",
  main = TISSUE,
  las = 1, pch = ".", cex = 4
)
lines(lowess(x, y), col = "red", lwd = 2)


# Define day-specific HC - NC contrasts.
cont_mat <- makeContrasts(
  HC_vs_NC_day_01 = dietHC,
  HC_vs_NC_day_02 = dietHC + dietHC.day_categday_02,
  HC_vs_NC_day_03 = dietHC + dietHC.day_categday_03,
  HC_vs_NC_day_04 = dietHC + dietHC.day_categday_04,
  HC_vs_NC_day_10 = dietHC + dietHC.day_categday_10,
  HC_vs_NC_day_15 = dietHC + dietHC.day_categday_15,
  HC_vs_NC_day_22 = dietHC + dietHC.day_categday_22,
  levels = design
)

contrast_fit <- contrasts.fit(fit, cont_mat)
stopifnot(identical(names(gssizes), rownames(contrast_fit$coefficients)))

fit_contr <- eBayes(contrast_fit, robust = TRUE, trend = sqrt(gssizes))
contrast_names <- colnames(cont_mat)

# Complete pathway-level results
all_results <- bind_rows(
  lapply(
    contrast_names,
    function(contrast_name) {
      topTable(
        fit_contr,
        coef = contrast_name,
        number = Inf,
        sort.by = "none"
      ) %>%
        rownames_to_column("pathway") %>%
        mutate(
          tissue = TISSUE,
          contrast = contrast_name,
          day = as.integer(
            sub(
              "^HC_vs_NC_day_0?",
              "",
              contrast_name
            )
          ),
          direction = case_when(
            logFC > 0 ~ "Higher in HC",
            logFC < 0 ~ "Lower in HC",
            TRUE ~ "No difference"
          )
        ) %>%
        select(
          tissue,
          contrast,
          day,
          pathway,
          logFC,
          AveExpr,
          t,
          P.Value,
          adj.P.Val,
          B,
          direction
        )
    }
  )
)

# Sample sizes for each day-specific contrast
sample_counts <- meta %>%
  mutate(
    day = as.integer(
      sub(
        "^day_0?",
        "",
        as.character(day_categ)
      )
    )
  ) %>%
  count(
    day,
    diet,
    name = "n"
  ) %>%
  complete(
    day = c(1, 2, 3, 4, 10, 15, 22),
    diet = c("NC", "HC"),
    fill = list(n = 0)
  ) %>%
  pivot_wider(
    names_from = diet,
    values_from = n
  ) %>%
  mutate(
    n_total = HC + NC
  )

# Numbers tested and significant for each day
summary_by_day <- all_results %>%
  group_by(
    tissue,
    contrast,
    day
  ) %>%
  summarise(
    n_GO_BP_pathways_tested = n(),
    n_significant_FDR_main = sum(
      adj.P.Val < FDR_MAIN,
      na.rm = TRUE
    ),
    n_higher_HC_FDR_main = sum(
      adj.P.Val < FDR_MAIN & logFC > 0,
      na.rm = TRUE
    ),
    n_lower_HC_FDR_main = sum(
      adj.P.Val < FDR_MAIN & logFC < 0,
      na.rm = TRUE
    ),
    n_significant_FDR_supplementary = sum(
      adj.P.Val < FDR_SUPPLEMENTARY,
      na.rm = TRUE
    ),
    n_higher_HC_FDR_supplementary = sum(
      adj.P.Val < FDR_SUPPLEMENTARY & logFC > 0,
      na.rm = TRUE
    ),
    n_lower_HC_FDR_supplementary = sum(
      adj.P.Val < FDR_SUPPLEMENTARY & logFC < 0,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(
    sample_counts,
    by = "day"
  ) %>%
  mutate(
    FDR_main = FDR_MAIN,
    FDR_supplementary = FDR_SUPPLEMENTARY
  ) %>%
  select(
    tissue,
    contrast,
    day,
    HC,
    NC,
    n_total,
    n_GO_BP_pathways_tested,
    FDR_main,
    n_significant_FDR_main,
    n_higher_HC_FDR_main,
    n_lower_HC_FDR_main,
    FDR_supplementary,
    n_significant_FDR_supplementary,
    n_higher_HC_FDR_supplementary,
    n_lower_HC_FDR_supplementary
  ) %>%
  arrange(day)

# Top pathways for the main contrast heatmap
selected_per_day_df <- all_results %>%
  filter(
    adj.P.Val < FDR_MAIN,
    logFC != 0
  ) %>%
  group_by(
    contrast,
    day,
    direction
  ) %>%
  arrange(
    desc(abs(logFC)),
    adj.P.Val,
    .by_group = TRUE
  ) %>%
  mutate(rank_in_group = row_number()) %>%
  filter(
    rank_in_group <= if_else(direction == "Higher in HC", TOP_N_UP, TOP_N_DOWN)
  ) %>%
  select(-rank_in_group) %>%
  ungroup()


DE_bp <- unique(selected_per_day_df$pathway)

if (length(DE_bp) == 0) {
  stop("No pathways met the main-figure threshold.")
}

main_figure_summary <- data.frame(
  tissue = TISSUE,
  FDR = FDR_MAIN,
  n_unique_pathways_displayed = length(DE_bp)
)

# Export statistics from this authoritative run
write.csv(
  summary_by_day,
  file.path(
    STAT_DIR,
    "GSVA_sample_size_tested_significant_by_day.csv"
  ),
  row.names = FALSE
)

write.csv(
  all_results,
  file.path(
    STAT_DIR,
    "GSVA_all_pathways_all_day_contrasts.csv"
  ),
  row.names = FALSE
)

write.csv(
  all_results %>%
    filter(adj.P.Val < FDR_MAIN) %>%
    arrange(
      day,
      adj.P.Val,
      desc(abs(logFC))
    ),
  file.path(
    STAT_DIR,
    "GSVA_significant_pathways_FDR_main.csv"
  ),
  row.names = FALSE
)

write.csv(
  all_results %>%
    filter(adj.P.Val < FDR_SUPPLEMENTARY) %>%
    arrange(
      day,
      adj.P.Val,
      desc(abs(logFC))
    ),
  file.path(
    STAT_DIR,
    "GSVA_significant_pathways_FDR_supplementary.csv"
  ),
  row.names = FALSE
)

write.csv(
  selected_per_day_df,
  file.path(
    STAT_DIR,
    "GSVA_main_figure_top3_up_down.csv"
  ),
  row.names = FALSE
)

write.csv(
  main_figure_summary,
  file.path(
    STAT_DIR,
    "GSVA_main_figure_unique_pathway_count.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    tissue = TISSUE,
    FDR_main = FDR_MAIN,
    FDR_supplementary = FDR_SUPPLEMENTARY,
    es_bp_filt = es_bp,
    metadata = meta,
    design = design,
    design_bio = design_bio,
    corfit = corfit,
    cont_mat = cont_mat,
    fit_contr = fit_contr,
    all_results = all_results,
    sample_counts = sample_counts,
    summary_by_day = summary_by_day,
    selected_per_day_df = selected_per_day_df
  ),
  file.path(
    STAT_DIR,
    "GSVA_batch_tank_limma_complete_results.rds"
  )
)

# Main heatmap matrices
adjP_mat <- sapply(
  contrast_names,
  function(contrast_name) {
    tt <- topTable(
      fit_contr,
      coef = contrast_name,
      number = Inf,
      sort.by = "none"
    )

    tt$adj.P.Val
  }
)

rownames(adjP_mat) <- rownames(fit_contr)
colnames(adjP_mat) <- contrast_names

logFC_mat <- coef(fit_contr)[
  DE_bp,
  contrast_names,
  drop = FALSE
]

adjP_DE <- adjP_mat[
  DE_bp,
  contrast_names,
  drop = FALSE
]

mat_to_plot <- logFC_mat

max_abs_main <- max(
  abs(mat_to_plot),
  na.rm = TRUE
)

pal <- brewer.pal(
  11,
  "RdBu"
)

col_fun_main <- colorRamp2(
  c(
    -max_abs_main,
    0,
    max_abs_main
  ),
  pal[c(11, 6, 1)]
)

pval_symbols <- matrix(
  "",
  nrow = nrow(adjP_DE),
  ncol = ncol(adjP_DE),
  dimnames = dimnames(adjP_DE)
)

pval_symbols[adjP_DE < 0.05] <- "*"
pval_symbols[adjP_DE < 0.01] <- "**"
pval_symbols[adjP_DE < 0.001] <- "***"
pval_symbols[adjP_DE < 1e-4] <- "****"

new_colnames <- paste0(
  "Day ",
  sub(
    "^HC_vs_NC_day_0?",
    "",
    colnames(mat_to_plot)
  )
)

colnames(mat_to_plot) <- new_colnames
colnames(pval_symbols) <- new_colnames

heatmap_top_bp <- Heatmap(
  mat_to_plot,
  name = "GSVA score (HC - NC)",
  col = col_fun_main,
  cluster_columns = FALSE,
  cluster_rows = TRUE,
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 20),
  column_names_gp = gpar(fontsize = 20),
  column_names_rot = 90,
  row_names_max_width = unit(15, "cm"),
  width = unit(10, "cm"),
  heatmap_legend_param = list(
    title = "GSVA score (HC - NC)",
    direction = "horizontal",
    title_position = "topcenter",
    title_gp = gpar(
      fontsize = 20,
      fontface = "bold"
    ),
    labels_gp = gpar(fontsize = 18),
    legend_width = unit(10, "cm"),
    grid_width = unit(0.9, "cm"),
    grid_height = unit(0.9, "cm")
  ),
  cell_fun = function(j, i, x, y, w, h, fill) {
    symbol <- pval_symbols[i, j]

    if (nzchar(symbol)) {
      grid.text(
        symbol,
        x = x,
        y = y,
        gp = gpar(
          fontsize = 30,
          fontface = "bold",
          col = "black"
        )
      )
    }
  }
)

sig_legend <- Legend(
  title = "Significance",
  labels = c(
    "*   FDR < 0.05",
    "**  FDR < 0.01",
    "*** FDR < 0.001",
    "**** FDR < 1e-4"
  ),
  type = "text",
  title_gp = gpar(
    fontsize = 20,
    fontface = "bold"
  ),
  labels_gp = gpar(fontsize = 18)
)
heatmap_top_bp

pdf(
  file.path(
    OUTPUT_DIR,
    "heatmap_top_bp.pdf"
  ),
  width = 11,
  height = 12,
  useDingbats = FALSE
)

draw(
  heatmap_top_bp,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "right",
  heatmap_legend_list = list(sig_legend),
  padding = unit(
    c(2, 2, 2, 2),
    "mm"
  )
)

dev.off()

tiff(
  file.path(
    OUTPUT_DIR,
    "heatmap_top_bp.tiff"
  ),
  width = 11,
  height = 12,
  units = "in",
  res = 1200,
  compression = "lzw"
)

draw(
  heatmap_top_bp,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "right",
  heatmap_legend_list = list(sig_legend),
  padding = unit(
    c(2, 2, 2, 2),
    "mm"
  )
)

dev.off()

# Supplementary sample-level heatmap
DE_union <- unique(
  all_results$pathway[
    all_results$adj.P.Val < FDR_SUPPLEMENTARY
  ]
)

if (length(DE_union) == 0) {
  stop(
    "No pathways met the supplementary threshold: FDR < ",
    FDR_SUPPLEMENTARY
  )
}

logFC_all_DE <- coef(fit_contr)[
  DE_union,
  contrast_names,
  drop = FALSE
]

max_abs_effect <- apply(
  abs(logFC_all_DE),
  1,
  max,
  na.rm = TRUE
)

DE_union <- DE_union[
  order(
    max_abs_effect,
    decreasing = TRUE
  )
]

DE_es <- es_bp[
  DE_union,
  ,
  drop = FALSE
]

# Only for the supplementary sample-level heatmap:
# remove the known batch effect while preserving Diet x Day differences.
DE_es_clean <- removeBatchEffect(
  DE_es,
  batch = meta$batch,
  design = design_bio
)

do_zscore <- FALSE

if (do_zscore) {
  mat_plot <- t(
    scale(
      t(DE_es_clean)
    )
  )
  mat_plot[is.na(mat_plot)] <- 0
  hm_name <- "GSVA (z)"
} else {
  mat_plot <- DE_es_clean
  hm_name <- "GSVA score"
}

max_abs_supp <- max(
  abs(mat_plot),
  na.rm = TRUE
)

col_fun_supp <- colorRamp2(
  c(
    -max_abs_supp,
    0,
    max_abs_supp
  ),
  rev(
    colorRampPalette(
      brewer.pal(11, "RdBu")
    )(256)
  )[c(1, 128, 256)]
)

legend_breaks <- round(
  seq(
    -max_abs_supp,
    max_abs_supp,
    length.out = 5
  ),
  2
)

sample_hc <- hclust(
  as.dist(
    1 - cor(
      mat_plot,
      method = "spearman",
      use = "pairwise.complete.obs"
    )
  ),
  method = "complete"
)

path_hc <- hclust(
  as.dist(
    1 - cor(
      t(mat_plot),
      method = "pearson",
      use = "pairwise.complete.obs"
    )
  ),
  method = "complete"
)

day_num <- as.integer(
  sub(
    "^day_0?",
    "",
    as.character(meta$day_categ)
  )
)

meta <- meta %>%
  mutate(
    phase = factor(
      if_else(
        day_num %in% c(1, 2, 3, 4),
        "Early",
        "Late"
      ),
      levels = c("Early", "Late")
    ),
    diet_phase = factor(
      paste(
        diet,
        phase,
        sep = " - "
      ),
      levels = c(
        "NC - Early",
        "NC - Late",
        "HC - Early",
        "HC - Late"
      )
    )
  )

day_lab <- factor(
  paste0(
    "Day ",
    day_num
  ),
  levels = c(
    "Day 1",
    "Day 2",
    "Day 3",
    "Day 4",
    "Day 10",
    "Day 15",
    "Day 22"
  )
)

diet_cols <- c(
  "NC" = "#44a7c4",
  "HC" = "#f99943"
)

day_cols <- c(
  "Day 1" = "#1b9e77",
  "Day 2" = "#d95f02",
  "Day 3" = "#7570b3",
  "Day 4" = "#e7298a",
  "Day 10" = "#66a61e",
  "Day 15" = "#e6ab02",
  "Day 22" = "#a6761d"
)

phase_cols <- c(
  "Early" = "#7b6fd6",
  "Late" = "#4daf4a"
)

dtg_cols <- c(
  "NC - Early" = "#6baed6",
  "NC - Late" = "#2171b5",
  "HC - Early" = "#fdae6b",
  "HC - Late" = "#d94801"
)

ha_all <- HeatmapAnnotation(
  diet = meta$diet,
  day = day_lab,
  phase = meta$phase,
  diet_phase = meta$diet_phase,
  col = list(
    diet = diet_cols,
    day = day_cols,
    phase = phase_cols,
    diet_phase = dtg_cols
  ),
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    diet = list(
      title = "Diet",
      title_gp = gpar(
        fontsize = 18,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 16)
    ),
    day = list(
      title = "Day",
      title_gp = gpar(
        fontsize = 18,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 16),
      ncol = 2
    ),
    phase = list(
      title = "Temporal Phase",
      title_gp = gpar(
        fontsize = 18,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 16)
    ),
    diet_phase = list(
      title = "Diet x Temporal Phase",
      title_gp = gpar(
        fontsize = 18,
        fontface = "bold"
      ),
      labels_gp = gpar(fontsize = 16),
      ncol = 2
    )
  )
)

ht_bp_samples <- Heatmap(
  mat_plot,
  name = hm_name,
  col = col_fun_supp,
  top_annotation = ha_all,
  height = unit(14, "cm"),
  use_raster = TRUE,
  raster_device = "png",
  raster_quality = 5,
  cluster_columns = as.dendrogram(sample_hc),
  cluster_rows = as.dendrogram(path_hc),
  show_column_names = FALSE,
  show_row_names = FALSE,
  column_title = NULL,
  row_title = paste0(
    "DE pathways FDR < ",
    format(
      FDR_SUPPLEMENTARY,
      scientific = FALSE
    )
  ),
  row_title_gp = gpar(fontsize = 18),
  heatmap_legend_param = list(
    title = "GSVA score",
    at = legend_breaks,
    labels = legend_breaks,
    title_gp = gpar(
      fontsize = 20,
      fontface = "bold"
    ),
    labels_gp = gpar(fontsize = 16),
    direction = "vertical",
    legend_height = unit(14, "cm"),
    title_position = "leftcenter-rot"
  )
)

pdf(
  file.path(
    OUTPUT_DIR,
    "BP_sample_pathway_heatmap.pdf"
  ),
  width = 12,
  height = 8,
  useDingbats = FALSE
)

draw(
  ht_bp_samples,
  heatmap_legend_side = "right",
  annotation_legend_side = "bottom",
  align_heatmap_legend = "heatmap_center",
  merge_legends = FALSE
)

dev.off()

tiff(
  file.path(
    OUTPUT_DIR,
    "BP_sample_pathway_heatmap.tiff"
  ),
  width = 10,
  height = 10,
  units = "in",
  res = 1200,
  compression = "lzw"
)

draw(
  ht_bp_samples,
  heatmap_legend_side = "right",
  annotation_legend_side = "bottom",
  align_heatmap_legend = "heatmap_center",
  merge_legends = FALSE
)

dev.off()

writeLines(
  capture.output(sessionInfo()),
  file.path(
    OUTPUT_DIR,
    "sessionInfo.txt"
  )
)

print(summary_by_day)
print(main_figure_summary)

message("Analysis and exports completed: ", OUTPUT_DIR)





set.seed(123)  # reproducibility for the bootstrap

boot_median_ci <- function(x, n_boot = 2000, conf = 0.95) {
  x <- x[!is.na(x)]
  if (length(x) < 2) {
    return(c(median = if (length(x) == 1) x else NA_real_,
             lower = NA_real_, upper = NA_real_))
  }
  boot_meds <- replicate(n_boot, median(sample(x, length(x), replace = TRUE)))
  alpha <- (1 - conf) / 2
  c(
    median = median(x),
    lower  = unname(quantile(boot_meds, alpha, na.rm = TRUE)),
    upper  = unname(quantile(boot_meds, 1 - alpha, na.rm = TRUE))
  )
}

activation_summary <- all_results %>%
  group_by(tissue, day) %>%
  summarise(
    boot = list(boot_median_ci(abs(logFC))),
    n_tested = n(),
    .groups = "drop"
  ) %>%
  mutate(
    median_abs_delta_gsva = purrr::map_dbl(boot, "median"),
    ci_lower              = purrr::map_dbl(boot, "lower"),
    ci_upper              = purrr::map_dbl(boot, "upper")
  ) %>%
  select(-boot) %>%
  right_join(
    tibble(day = c(1, 2, 3, 4, 10, 15, 22)),
    by = "day"
  ) %>%
  mutate(
    tissue = TISSUE,
    layer  = "GSVA_GO_BP"
  ) %>%
  arrange(day) %>%
  mutate(row_id = paste(tissue, layer, day, sep = "_")) %>%
  column_to_rownames("row_id") %>%
  select(tissue, layer, day, median_abs_delta_gsva, ci_lower, ci_upper, n_tested)


combined <- activation_summary %>%
  mutate(
    day_lab      = factor(paste0("Day ", day),
                          levels = paste0("Day ", c(1, 2, 3, 4, 10, 15, 22))),
    day_idx      = as.numeric(day_lab),
    tissue_layer = factor(paste(tissue, layer, sep = " - "))
  )

ggplot(combined, aes(x = day_idx, y = median_abs_delta_gsva, group = tissue_layer)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), fill = "#fdae6b", alpha = 0.4) +
  geom_line(linewidth = 1, color = "#d94801") +
  geom_point(aes(size = n_tested), color = "#d94801") +
  scale_x_continuous(breaks = 1:7, labels = levels(combined$day_lab)) +
  scale_size_continuous(range = c(2, 8), name = "n features tested") +
  theme_grey(base_size = 13) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  labs(x = NULL, y = "Median |\u0394 GSVA score| (bootstrap 95% CI)",
       title = paste("GSVA: HC-vs-NC effect size dynamics -", unique(combined$tissue)))


saveRDS(
  activation_summary,
  file.path(STAT_DIR, paste0("gsva_", tolower(TISSUE), "_median_abs_delta_gsva.rds"))
)

write.csv(
  activation_summary,
  file.path(STAT_DIR, paste0("gsva_", tolower(TISSUE), "_median_abs_delta_gsva.csv")),
  row.names = TRUE
)



# Count significant BP terms
bp_summary <- all_results %>%
  group_by(tissue, day) %>%
  summarise(
    n_tested = n(),
    n_sig = sum(adj.P.Val < 0.05, na.rm = TRUE),
    n_HC_up = sum(adj.P.Val < 0.05 & logFC > 0, na.rm = TRUE),
    n_HC_down = sum(adj.P.Val < 0.05 & logFC < 0, na.rm = TRUE),
    pct_sig = round(100 * n_sig / n_tested, 2),
    .groups = "drop"
  )

print(bp_summary)

# Prepare plot
dot_data <- bp_summary %>%
  select(day, n_HC_up, n_HC_down) %>%
  pivot_longer(
    cols = c(n_HC_up, n_HC_down),
    names_to = "direction",
    values_to = "n_terms"
  ) %>%
  mutate(
    direction = recode(
      direction,
      n_HC_up   = "HC > NC",
      n_HC_down = "HC < NC"
    ),
    direction = factor(
      direction,
      levels = c("HC < NC", "HC > NC")
    ),
    day = factor(
      day,
      levels = c(1, 2, 3, 4, 10, 15, 22)
    ),
    analysis = "GO BP"
  )

# Plot
p_bp <- ggplot(
  dot_data,
  aes(
    x = direction,
    y = analysis,
    size = n_terms,
    colour = direction
  )
) +
  geom_point(alpha = 0.80) +
  
  geom_text(
    aes(
      label = n_terms,
      vjust = ifelse(direction == "HC > NC", -0.8, 1.5)
    ),
    colour = "black",
    size = 5
  ) +
  
  facet_wrap(
    ~ day,
    nrow = 1,
    labeller = labeller(
      day = function(d) paste("Day", d)
    )
  ) +
  
  scale_colour_manual(
    values = c(
      "HC < NC" = "#44a7c4",
      "HC > NC" = "#f99943"
    )
  ) +
  
  scale_size_area(
    name = "Number of significant BP terms\n(FDR < 0.05)",
    max_size = 20
  ) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_gray(base_size = 14) +
  
  theme(
    strip.text = element_text(
      size = 18,
      face = "bold"
    ),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

# Save
ggsave(
  file.path(OUTPUT_DIR, "BP_terms_up_down_by_day.pdf"),
  p_bp,
  width = 10,
  height = 4.5
)

ggsave(
  file.path(OUTPUT_DIR, "BP_terms_up_down_by_day.tiff"),
  p_bp,
  width = 10,
  height = 4.5,
  units = "in",
  dpi = 1200,
  compression = "lzw"
)

