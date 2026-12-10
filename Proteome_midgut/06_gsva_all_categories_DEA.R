suppressPackageStartupMessages({
  library(limma)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# Settings ----------------------------------------------------------------

TISSUE <- "Midgut"  # "Midgut" or "Liver"

# Point this to the matching tissue's GSVA RDS when switching tissues.
INPUT_RDS <- "05_gsva/sample_geneterms_matrix_fullnames.rds"
METADATA_TSV <- "STPN2309_metadata_all.tsv"

OUT_DIR <- paste0("05_gsva_all_categories_", tolower(TISSUE))
BP_FILE <- file.path(
  paste0("06_gsva_bp_heatmaps_", tolower(TISSUE), "_batch_tank"),
  "statistics",
  "GSVA_sample_size_tested_significant_by_day.csv"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

days <- c(1, 2, 3, 4, 10, 15, 22)
FDR <- 0.05

# Load scores and align metadata ------------------------------------------

obj <- readRDS(INPUT_RDS)
meta_all <- read.delim(METADATA_TSV)

# Use the same sample order as in the GO BP analysis.
samples <- intersect(colnames(obj$es_bp), obj$metadata$sample)
meta <- obj$metadata[match(samples, obj$metadata$sample), , drop = FALSE]

batch_col <- if (TISSUE == "Liver") {
  "trout_liver_batch"
} else {
  "gut_proteome_batch"
}

meta$batch <- factor(meta_all[[batch_col]][
  match(meta$sample, meta_all$sampleID_STPN2309)
])
meta$diet <- factor(meta$diet, levels = c("NC", "HC"))
meta$day_categ <- factor(
  meta$day_categ,
  levels = sprintf("day_%02d", days)
)
meta$rearing_tank <- factor(meta$rearing_tank)

stopifnot(
  length(samples) > 0L,
  identical(as.character(meta$sample), samples),
  !anyNA(meta[c("batch", "diet", "day_categ", "rearing_tank")])
)

# Design and day-specific contrasts ---------------------------------------

design <- model.matrix(~ diet * day_categ + batch, data = meta)
colnames(design) <- make.names(colnames(design))

stopifnot(qr(design)$rank == ncol(design))

cont_mat <- makeContrasts(
  Day1  = dietHC,
  Day2  = dietHC + dietHC.day_categday_02,
  Day3  = dietHC + dietHC.day_categday_03,
  Day4  = dietHC + dietHC.day_categday_04,
  Day10 = dietHC + dietHC.day_categday_10,
  Day15 = dietHC + dietHC.day_categday_15,
  Day22 = dietHC + dietHC.day_categday_22,
  levels = design
)

# Match fitted rows to the effective sizes retained by GSVA ---------------

sizes_all <- GSVA::geneSetSizes(obj$es_all)
set_ids <- names(sizes_all)
set_prefix <- sub(":.*$", "", set_ids)
pathway_prefixes <- setdiff(unique(set_prefix), c("BP", "MF", "CC"))

get_set_sizes <- function(terms, prefixes, category) {
  # Try each collection separately so labels shared across collections
  # cannot silently match the wrong pathway.
  matches <- lapply(prefixes, function(prefix) {
    ids <- set_ids[set_prefix == prefix]
    
    if (all(terms %in% ids)) {
      return(ids[match(terms, ids)])
    }
    
    mapping <- unique(obj$t2n_all[
      obj$t2n_all$term_full %in% ids & obj$t2n_all$name %in% terms,
      c("term_full", "name")
    ])
    
    if (anyDuplicated(mapping$name) || !all(terms %in% mapping$name)) {
      return(NULL)
    }
    
    mapping$term_full[match(terms, mapping$name)]
  })
  
  matched <- which(!vapply(matches, is.null, logical(1)))
  if (length(matched) != 1L) {
    stop(
      "Could not identify a unique GSVA collection for ", category,
      ". Candidate prefixes: ", paste(prefixes, collapse = ", ")
    )
  }
  
  sizes <- setNames(as.numeric(sizes_all[matches[[matched]]]), terms)
  stopifnot(all(is.finite(sizes)), all(sizes > 0))
  sizes
}

# Fit one category and test the HC–NC contrasts ----------------------------

analyse_category <- function(scores, category, prefixes) {
  scores <- scores[, samples, drop = FALSE]
  n_before <- nrow(scores)
  scores <- scores[rowMeans(!is.finite(scores)) <= 0.30, , drop = FALSE]
  
  message(category, ": retained ", nrow(scores), " of ", n_before, " terms")
  if (nrow(scores) == 0L) {
    stop("No terms passed the missing-score filter for ", category)
  }
  
  corfit <- duplicateCorrelation(
    scores,
    design = design,
    block = meta$rearing_tank
  )
  
  fit <- lmFit(
    scores,
    design = design,
    block = meta$rearing_tank,
    correlation = corfit$consensus.correlation
  )
  
  contrast_fit <- contrasts.fit(fit, cont_mat)
  terms <- rownames(contrast_fit$coefficients)
  set_sizes <- get_set_sizes(terms, prefixes, category)
  
  stopifnot(
    identical(names(set_sizes), terms),
    length(set_sizes) == length(contrast_fit$sigma)
  )
  
  fit <- eBayes(
    contrast_fit,
    robust = TRUE,
    trend = sqrt(set_sizes)
  )
  
  tests <- decideTests(
    fit,
    method = "separate",
    adjust.method = "BH",
    p.value = FDR
  )
  
  list(
    summary = data.frame(
      day = days,
      category = category,
      tested = colSums(!is.na(tests)),
      higher_HC = colSums(tests == 1, na.rm = TRUE),
      lower_HC = colSums(tests == -1, na.rm = TRUE),
      row.names = NULL
    ),
    diagnostic = data.frame(
      category = category,
      term = terms,
      set_size = unname(set_sizes),
      residual_sd = contrast_fit$sigma,
      row.names = NULL
    )
  )
}

results <- list(
  analyse_category(obj$es_mf, "GO MF", "MF"),
  analyse_category(obj$es_cc, "GO CC", "CC"),
  analyse_category(obj$es_kegg, "KEGG", pathway_prefixes),
  analyse_category(obj$es_rp, "Reactome", pathway_prefixes)
)

# Save size–variance diagnostics for the four fitted collections -----------

plot_size_diagnostics <- function(results, path) {
  pdf(path, width = 10, height = 8)
  on.exit(dev.off(), add = TRUE)
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 2.5, 1))
  
  for (result in results) {
    diagnostic <- result$diagnostic
    keep <- is.finite(diagnostic$residual_sd)
    x <- sqrt(diagnostic$set_size[keep])
    y <- diagnostic$residual_sd[keep]
    
    plot(
      x, y,
      pch = 16, cex = 0.6,
      col = ifelse(diagnostic$set_size[keep] == 5, "firebrick", "grey60"),
      xlab = "Square root of GSVA gene-set size",
      ylab = "Residual SD of GSVA scores",
      main = paste(TISSUE, diagnostic$category[1])
    )
    
    if (length(unique(x)) >= 2L) {
      lines(lowess(x, y), lwd = 2)
    }
  }
}

plot_size_diagnostics(
  results,
  file.path(OUT_DIR, "GSVA_size_variance_diagnostics.pdf")
)

# Import GO BP results from the separate size-adjusted BP analysis --------

bp <- read.csv(BP_FILE)
stopifnot(length(bp$day) == length(days), setequal(bp$day, days))

summary_bp <- data.frame(
  day = bp$day,
  category = "GO BP",
  tested = bp$n_GO_BP_pathways_tested,
  higher_HC = bp$n_higher_HC_FDR_main,
  lower_HC = bp$n_lower_HC_FDR_main
)

category_order <- c("GO BP", "GO MF", "GO CC", "KEGG", "Reactome")

summary_all <- bind_rows(
  summary_bp,
  bind_rows(lapply(results, function(result) result$summary))
) %>%
  mutate(category = factor(category, levels = category_order)) %>%
  arrange(category, day)

print(summary_all)

write.csv(
  summary_all,
  file.path(OUT_DIR, "GSVA_significant_terms_by_day.csv"),
  row.names = FALSE
)

# Summary dot plot --------------------------------------------------------

plot_df <- summary_all %>%
  pivot_longer(
    cols = c(higher_HC, lower_HC),
    names_to = "direction",
    values_to = "n_terms"
  ) %>%
  mutate(
    pct_terms = if_else(tested > 0, 100 * n_terms / tested, NA_real_),
    direction = recode(
      direction,
      higher_HC = "HC > NC",
      lower_HC = "HC < NC"
    ),
    direction = factor(direction, levels = c("HC > NC", "HC < NC")),
    day = factor(day, levels = days),
    category = factor(category, levels = rev(category_order))
  )

# Retain the original 0–60% scale unless a result exceeds it.
size_max <- max(60, 10 * ceiling(max(plot_df$pct_terms, na.rm = TRUE) / 10))

p <- ggplot(
  plot_df,
  aes(x = direction, y = category, size = pct_terms, colour = direction)
) +
  geom_point(
    data = subset(plot_df, n_terms > 0),
    alpha = 0.80
  ) +
  geom_text(
    data = subset(plot_df, n_terms > 0),
    aes(
      label = n_terms,
      vjust = ifelse(direction == "HC > NC", -0.8, 1.5)
    ),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ day,
    nrow = 1,
    drop = FALSE,
    labeller = labeller(day = function(d) paste("Day", d))
  ) +
  scale_size_area(
    name = "Significant terms (%)\n(BH FDR 5%)",
    limits = c(0, size_max),
    breaks = seq(0, size_max, by = 10),
    max_size = 20
  ) +
  scale_colour_manual(
    name = "Direction\n(HC vs NC)",
    values = c("HC < NC" = "#44a7c4", "HC > NC" = "#f99943")
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  coord_cartesian(clip = "off") +
  guides(colour = guide_legend(override.aes = list(size = 6))) +
  labs(x = NULL, y = "Functional terms") +
  theme_gray(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 18),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 18, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    axis.title.y = element_text(size = 18, face = "bold"),
    plot.margin = margin(5.5, 25, 5.5, 5.5)
  )

print(p)

ggsave(
  file.path(OUT_DIR, "GSVA_all_categories_dotplot.pdf"),
  p, width = 11, height = 6
)

ggsave(
  file.path(OUT_DIR, "GSVA_all_categories_dotplot.tiff"),
  p, width = 11, height = 6, dpi = 1200, compression = "lzw"
)