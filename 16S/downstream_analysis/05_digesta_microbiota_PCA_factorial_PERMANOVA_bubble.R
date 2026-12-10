suppressPackageStartupMessages({
  library(microeco)
  library(vegan)
  library(dplyr)
  
  library(ggplot2)
  library(patchwork)
})

INPUT_RDATA <- "RData/16s_dataset_dig_rarefied.RData"
METADATA_FILE <- "STPN2309_metadata_all.tsv"
MICROBIOTA_ID_COL <- "SampleID_digesta_microbiota_PGTB"
OUTPUT_DIR <- file.path("PCA_PERMANOVA_digesta_filtered20_CLR", "factorial")
MIN_PREVALENCE <- 0.20
MIN_MEAN_RA <- 0.0001  # 0.01% mean relative abundance
CLR_PSEUDOCOUNT <- 1
SEED <- 42
N_PERM <- 9999
DAY_VALUES <- c(1, 2, 3, 4, 10, 15, 22)

DIET_COLS  <- c(NC = "#44a7c4", HC = "#f99943")
PHASE_COLS <- c(Early = "#dc6682", Late = "#31ac9e")
DP_COLS <- c("NC Early" = "#81c4dc", "NC Late" = "#247eaa",
             "HC Early" = "#f9b981", "HC Late" = "#df823b")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

# ----- Load rarefied microeco object -------------------------------------------
stopifnot(file.exists(INPUT_RDATA), file.exists(METADATA_FILE))
env <- new.env(parent = globalenv())
loaded_names <- load(INPUT_RDATA, envir = env)
micro_names <- loaded_names[vapply(loaded_names, function(nm) {
  inherits(get(nm, envir = env), "microtable")
}, logical(1))]
if (length(micro_names) != 1) {
  stop("Expected exactly one microeco microtable. Found: ",
       paste(micro_names, collapse = ", "))
}
dataset <- get(micro_names, envir = env)
cat("Loaded microeco object:", micro_names, "\n")

# ----- Match samples BEFORE feature filtering ---------------------------------
meta <- read.delim(METADATA_FILE, check.names = FALSE)
stopifnot(all(c("sampleID_STPN2309", MICROBIOTA_ID_COL,
                "diet", "day_categ") %in% names(meta)))
meta[[MICROBIOTA_ID_COL]] <- trimws(as.character(meta[[MICROBIOTA_ID_COL]]))
meta$sampleID_STPN2309 <- trimws(as.character(meta$sampleID_STPN2309))
meta <- meta[!is.na(meta[[MICROBIOTA_ID_COL]]) &
               nzchar(meta[[MICROBIOTA_ID_COL]]) &
               meta$diet %in% c("NC", "HC"), , drop = FALSE]
stopifnot(!anyDuplicated(meta[[MICROBIOTA_ID_COL]]),
          !anyDuplicated(meta$sampleID_STPN2309))

# microeco stores ASVs x samples (rarefied counts).
counts <- as.matrix(dataset$otu_table)
storage.mode(counts) <- "numeric"
colnames(counts) <- trimws(colnames(counts))
stopifnot(!anyDuplicated(colnames(counts)), all(is.finite(counts)),
          all(counts >= 0))
ids <- colnames(counts)[colnames(counts) %in% meta[[MICROBIOTA_ID_COL]]]
if (length(ids) < 4) stop("Too few microbiota IDs matched metadata.")
meta <- meta[match(ids, meta[[MICROBIOTA_ID_COL]]), , drop = FALSE]
counts <- counts[, ids, drop = FALSE]
stopifnot(identical(colnames(counts), meta[[MICROBIOTA_ID_COL]]))
cat("Matched:", length(ids), "samples;", nrow(counts), "initial ASVs\n")

# ----- Filter BEFORE CLR; criteria assessed across all matched fish -----------
# An ASV must pass BOTH: >=20% sample prevalence and >=0.01% mean RA.
lib_sizes <- colSums(counts)
if (any(lib_sizes <= 0)) stop("One or more samples have zero library size.")
prevalence <- rowMeans(counts > 0)
mean_ra <- rowMeans(sweep(counts, 2, lib_sizes, "/"))
keep_asv <- prevalence >= MIN_PREVALENCE & mean_ra >= MIN_MEAN_RA
filter_table <- data.frame(ASV = rownames(counts),
                           prevalence = prevalence,
                           mean_relative_abundance = mean_ra,
                           retained = keep_asv)
write.csv(filter_table, file.path(OUTPUT_DIR, "ASV_filtering_inventory.csv"),
          row.names = FALSE)
cat("ASVs retained:", sum(keep_asv), "/", length(keep_asv),
    "(prevalence >=", MIN_PREVALENCE, "; mean RA >=", MIN_MEAN_RA, ")\n")
if (sum(keep_asv) < 2) stop("Fewer than two ASVs pass filtering.")

# ----- CLR with microeco on the filtered rarefied ASV counts ------------------
filtered <- dataset$clone(deep = TRUE)
filtered$otu_table <- as.data.frame(counts[keep_asv, , drop = FALSE],
                                    check.names = FALSE)
# Restrict sample metadata to the same sample IDs, if present.
if (!is.null(filtered$sample_table)) {
  stopifnot(all(ids %in% rownames(filtered$sample_table)))
  filtered$sample_table <- filtered$sample_table[ids, , drop = FALSE]
}
filtered$tidy_dataset()
clr_obj <- microeco::trans_norm$new(dataset = filtered)$norm(
  method = "clr", pseudocount = CLR_PSEUDOCOUNT
)
stopifnot(inherits(clr_obj, "microtable"))
X <- as.data.frame(t(as.matrix(clr_obj$otu_table)), check.names = FALSE)
X <- X[ids, , drop = FALSE]
rownames(X) <- meta$sampleID_STPN2309
rownames(meta) <- meta$sampleID_STPN2309
stopifnot(identical(rownames(meta), rownames(X)))
cat("Filtered CLR matrix:", nrow(X), "samples x", ncol(X), "ASVs\n")

meta$diet <- factor(meta$diet, levels = c("NC", "HC"))
meta$phase <- case_when(
  meta$day_categ %in% sprintf("day_%02d", 1:4) ~ "Early",
  meta$day_categ %in% sprintf("day_%02d", c(10, 15, 22)) ~ "Late",
  TRUE ~ NA_character_
)
meta$phase <- factor(meta$phase, levels = c("Early", "Late"))
meta$day_categ <- factor(meta$day_categ,
                         levels = sprintf("day_%02d", c(1:4, 10, 15, 22)))
stopifnot(!anyNA(meta$phase), !anyNA(meta$day_categ))

X[] <- lapply(X, function(v) suppressWarnings(as.numeric(as.character(v))))
colnames(X) <- make.unique(gsub("\\s+", "", trimws(colnames(X))))
valid <- vapply(X, function(v) sum(is.finite(v)) > 1 && sd(v, na.rm = TRUE) > 1e-8,
                logical(1))
X <- X[, valid, drop = FALSE]
stopifnot(ncol(X) >= 2)
cat("Retained:", ncol(X), "nonconstant CLR ASVs after matching\n")
# No feature-wise z-scoring: Euclidean distance on CLR = Aitchison distance.
X <- as.matrix(X)
stopifnot(all(is.finite(X)))


# ONE SHARED PCA ---------------------------------------------------------------
pca <- prcomp(X, center = TRUE, scale. = FALSE)
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
scores <- data.frame(sample_id = rownames(X), pca$x[, 1:2, drop = FALSE])
write.csv(cbind(scores, meta[, c("diet", "phase", "day_categ")]),
          file.path(OUTPUT_DIR, "global_PCA_scores.csv"), row.names = FALSE)

# PCA FIGURES — SAME FOUR GROUPINGS, NO STATISTICAL ANNOTATIONS -----------------
make_pca <- function(selection, grouping, colors, title) {
  df <- scores[selection, , drop = FALSE]
  df$group <- droplevels(factor(grouping[selection], levels = names(colors)))
  legend_title <- if (identical(title, "Temporal phase")) "Temporal phase" else "Diet"
  ggplot(df, aes(PC1, PC2, colour = group, fill = group)) +
    stat_ellipse(geom = "polygon", alpha = 0.13, colour = NA,
                 show.legend = FALSE) +
    stat_ellipse(linewidth = 0.85, show.legend = FALSE) +
    geom_point(shape = 21, size = 3.5, stroke = 0.55,
               colour = "black", alpha = 0.90) +
    scale_colour_manual(values = colors, name = legend_title) +
    scale_fill_manual(values = colors, name = legend_title) +
    labs(title = title,
         x = sprintf("PC1 (%.1f%%)", variance[1]),
         y = sprintf("PC2 (%.1f%%)", variance[2])) +
    guides(colour = "none",
           fill = guide_legend(override.aes = list(
             shape = 21, size = 5, colour = "black", stroke = 0.65,
             alpha = 1))) +
    theme_classic(base_size = 15) +
    theme(
      plot.title = element_text(size = 20, face = "bold"),
      axis.title = element_text(size = 19, face = "bold"),
      axis.text = element_text(size = 16, colour = "black"),
      legend.position = "bottom",
      legend.title = element_text(size = 18, face = "bold"),
      legend.text = element_text(size = 16),
      legend.key.size = grid::unit(0.9, "cm"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

all_samples <- rep(TRUE, nrow(meta))
p1 <- make_pca(all_samples, meta$diet, DIET_COLS, "Diet")
p2 <- make_pca(all_samples, meta$phase, PHASE_COLS, "Temporal phase")
p3 <- make_pca(meta$phase == "Early", meta$diet, DIET_COLS,
               "Early: NC vs HC")
p4 <- make_pca(meta$phase == "Late", meta$diet, DIET_COLS,
               "Late: NC vs HC")

four_panel <- ((p1 | p2) / (p3 | p4)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.box = "horizontal")

print(four_panel)
ggsave(file.path(OUTPUT_DIR, "PCA_4panel_custom.pdf"), four_panel,
       width = 12, height = 12, device = cairo_pdf, bg = "white")
ggsave(file.path(OUTPUT_DIR, "PCA_4panel_custom.tiff"), four_panel,
       width = 12, height = 12, dpi = 1200, compression = "lzw", bg = "white")
saveRDS(four_panel, file.path(OUTPUT_DIR, "PCA_4panel_custom.rds"))

# PERMANOVA — MARGINAL MAIN EFFECTS + FACTORIAL INTERACTION -------------------
# Day and Diet: additive model, adjusted for each other.
# Day:Diet: full factorial model, adjusted for both main effects.
# Raw permutation p-values only. No FDR adjustment.

d_full <- dist(X, method = "euclidean")
dat_full <- data.frame(
  Day = meta$day_categ,
  Diet = meta$diet
)

# 1. Main effects: marginal tests
set.seed(SEED)
fit_main <- vegan::adonis2(
  d_full ~ Day + Diet,
  data = dat_full,
  permutations = N_PERM,
  by = "margin"
)

# 2. Interaction: full factorial model
set.seed(SEED)
fit_interaction <- vegan::adonis2(
  d_full ~ Day * Diet,
  data = dat_full,
  permutations = N_PERM,
  by = "margin"
)

print(fit_main)
print(fit_interaction)

write.csv(
  as.data.frame(fit_main),
  file.path(OUTPUT_DIR, "PERMANOVA_marginal_main_effects.csv")
)

write.csv(
  as.data.frame(fit_interaction),
  file.path(OUTPUT_DIR, "PERMANOVA_factorial_interaction.csv")
)

# 3. Combine results for the bubble heatmap
factorial_results <- data.frame(
  Effect = c("Day", "Diet", "Diet x Day"),
  n = nrow(meta),
  
  R2 = c(
    fit_main["Day", "R2"],
    fit_main["Diet", "R2"],
    fit_interaction["Day:Diet", "R2"]
  ),
  
  F_value = c(
    fit_main["Day", "F"],
    fit_main["Diet", "F"],
    fit_interaction["Day:Diet", "F"]
  ),
  
  p_value = c(
    fit_main["Day", "Pr(>F)"],
    fit_main["Diet", "Pr(>F)"],
    fit_interaction["Day:Diet", "Pr(>F)"]
  ),
  
  stringsAsFactors = FALSE
)

# PERMANOVA — NC VS HC WITHIN EACH DAY -----------------------------------------
per_day <- lapply(DAY_VALUES, function(day) {
  ix <- which(meta$day_categ == sprintf("day_%02d", day))
  dat_day <- data.frame(Diet = droplevels(meta$diet[ix]))
  if (nlevels(dat_day$Diet) != 2L || any(table(dat_day$Diet) < 2L))
    stop("Insufficient NC/HC samples on Day ", day)
  d_day <- dist(X[ix, , drop = FALSE], method = "euclidean")
  set.seed(SEED)
  fit <- vegan::adonis2(d_day ~ Diet, data = dat_day,
                        permutations = N_PERM)
  data.frame(
    Effect = paste0("D", day), n = length(ix),
    R2 = as.numeric(fit["Model", "R2"]),
    F_value = as.numeric(fit["Model", "F"]),
    p_value = as.numeric(fit["Model", "Pr(>F)"])
  )
})
per_day <- dplyr::bind_rows(per_day)
write.csv(per_day, file.path(OUTPUT_DIR, "Diet_by_day_PERMANOVA.csv"),
          row.names = FALSE)

# One clean, raw-p table ready for the cross-omics bubble heatmap.
summary <- dplyr::bind_rows(factorial_results, per_day) %>%
  mutate(Dataset = "Digesta microbiota", R2_percent = 100 * R2) %>%
  select(Dataset, Effect, n, R2, R2_percent, F_value, p_value)
write.csv(summary, file.path(OUTPUT_DIR, "PERMANOVA_bubble_input_raw_p.csv"),
          row.names = FALSE)
print(summary)

# BUBBLE HEATMAP
effect_order <- c("Day", "Diet", "Diet x Day", paste0("D", DAY_VALUES))

bubble_data <- summary %>%
  mutate(
    Effect = factor(Effect, levels = effect_order),
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE ~ ""
    )
  )

if (any(bubble_data$R2_percent > 40, na.rm = TRUE)) {
  warning("Some R² values exceed 40%; increase the common scale for ALL omics figures.")
}

p_bubble <- ggplot(bubble_data, aes(x = Effect, y = Dataset)) +
  geom_tile(fill = "grey92", colour = "white", linewidth = 0.8,
            width = 0.98, height = 0.98) +
  geom_point(aes(size = R2_percent), shape = 21,
             fill = "#8FAAB5", colour = "black", stroke = 0.4,
             alpha = 0.9) +
  geom_text(
    aes(label = sprintf("R²\n%.2f%%", R2_percent)),
    nudge_y = -0.32,
    size = 4,
    fontface = "bold",
    lineheight = 0.85,
    colour = "black"
  ) +
  geom_text(aes(label = sig), fontface = "bold", size = 4.2,
            colour = "black") +
  scale_size_area(
    name = expression(PERMANOVA ~ R^2 ~ " (%)"),
    max_size = 18,
    limits = c(0, 40),
    breaks = c(0, 10, 20, 30)
  ) +
  scale_x_discrete(
    limits = effect_order,
    labels = c(
      "Day" = "Day", "Diet" = "Diet", "Diet x Day" = "Diet × Day",
      "D1" = "Diet Day 1", "D2" = "Diet Day 2",
      "D3" = "Diet Day 3", "D4" = "Diet Day 4",
      "D10" = "Diet Day 10", "D15" = "Diet Day 15",
      "D22" = "Diet Day 22"
    ),
    expand = expansion(add = 0.5)
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      size = 14,
      colour = "black",
      angle = 90,
      face = "bold",
      hjust = 1,
      vjust = 0.5,
      margin = margin(t = -8)
    ),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    legend.position = "bottom"
  )

print(p_bubble)
ggsave(file.path(OUTPUT_DIR, "PERMANOVA_factorial_bubble.pdf"),
       p_bubble, width = 7.5, height = 4, device = cairo_pdf, bg = "white")
ggsave(file.path(OUTPUT_DIR, "PERMANOVA_factorial_bubble.tiff"),
       p_bubble, width = 7.5, height = 4, dpi = 1200,
       compression = "lzw", bg = "white")
saveRDS(p_bubble, file.path(OUTPUT_DIR, "PERMANOVA_factorial_bubble.rds"))

capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "sessionInfo.txt"))
cat("\nDone. PCA figures and raw PERMANOVA results saved in: ",
    OUTPUT_DIR, "\n", sep = "")
