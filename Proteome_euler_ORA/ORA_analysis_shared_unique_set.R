options(mc.cores = 1)

if (requireNamespace("future", quietly = TRUE))
  future::plan(future::sequential)

if (requireNamespace("BiocParallel", quietly = TRUE))
  BiocParallel::register(BiocParallel::SerialParam())

if (requireNamespace("foreach", quietly = TRUE))
  foreach::registerDoSEQ()

if (requireNamespace("doParallel", quietly = TRUE))
  try(doParallel::stopImplicitCluster(), silent = TRUE)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})



# INPUT
MIDGUT_FILE <- "midgut_proteome_filtered.rds"
LIVER_FILE  <- "liver_proteome_filtered.rds"
STRING_TERMS_FILE <- "110079946.protein.enrichment.terms.v12.0.txt"
OUTDIR <- "ORA_GO_BP_shared_unique"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
MIN_GS_SIZE <- 10
MAX_GS_SIZE <- 500
all_inputs <- c(
  MIDGUT_FILE,
  LIVER_FILE,
  STRING_TERMS_FILE
)

missing_inputs <- all_inputs[!file.exists(all_inputs)]

if (length(missing_inputs)) {
  stop(
    "Input file(s) not found: ",
    paste(missing_inputs, collapse = ", ")
  )
}



# DETECTED PROTEINS
read_detected_protein_ids <- function(path, label) {
  
  x <- readRDS(path)
  
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop(label, " RDS must contain a samples-by-proteins matrix/data.frame.")
  }
  
  x <- as.matrix(x)
  
  if (!is.numeric(x)) {
    stop(label, " matrix must contain numeric abundance values.")
  }
  
  ids <- colnames(x)
  
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids))) {
    stop(label, " matrix must have protein IDs as column names.")
  }
  
  if (anyDuplicated(ids)) {
    stop(label, " matrix has duplicated protein IDs.")
  }
  
  unique(
    as.character(
      ids[colSums(is.finite(x) & x != 0) > 0]
    )
  )
}


midgut_detected <- read_detected_protein_ids(
  MIDGUT_FILE,
  "Midgut"
)

liver_detected <- read_detected_protein_ids(
  LIVER_FILE,
  "Liver"
)


# DEFINE THE THREE FRACTIONS
midgut_specific <- setdiff(
  midgut_detected,
  liver_detected
)

liver_specific <- setdiff(
  liver_detected,
  midgut_detected
)

shared_proteins <- intersect(
  midgut_detected,
  liver_detected
)


# Common ORA background = all proteins detected in either tissue
common_background <- union(
  midgut_detected,
  liver_detected
)

cat("\nDetected proteins\n")
cat("Midgut only: ", length(midgut_specific), "\n")
cat("Shared:      ", length(shared_proteins), "\n")
cat("Liver only:  ", length(liver_specific), "\n")
cat("Union:       ", length(common_background), "\n")

# GO BIOLOGICAL PROCESS ANNOTATIONS
ann <- readr::read_tsv(
  STRING_TERMS_FILE,
  comment = "#",
  col_names = c(
    "string_protein_id",
    "category",
    "term",
    "description"
  ),
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE
) %>%
  
  mutate(
    protein_id = sub(
      "^[^.]+\\.",
      "",
      string_protein_id
    )
  ) %>%
  
  filter(
    category == "Biological Process (Gene Ontology)"
  ) %>%
  
  transmute(
    term,
    gene = protein_id,
    name = description
  ) %>%
  
  distinct()


if (!nrow(ann)) {
  stop("No GO Biological Process annotations found.")
}


term2gene <- ann %>%
  select(term, gene) %>%
  distinct()

term2name <- ann %>%
  select(term, name) %>%
  distinct()

annotated_ids <- unique(term2gene$gene)

# ORA FUNCTION
run_bp_ora <- function(
    label,
    foreground_ids,
    common_background
) {
  
  out_dir <- file.path(
    OUTDIR,
    label
  )
  
  dir.create(
    out_dir,
    showWarnings = FALSE,
    recursive = TRUE
  )

  # Same annotated universe for ALL three ORAs
  universe <- intersect(
    common_background,
    annotated_ids
  )
  
  foreground <- intersect(
    foreground_ids,
    universe
  )
  
  
  cat("\n", label, "\n", sep = "")
  cat(
    "Detected foreground proteins: ",
    length(foreground_ids),
    "\n",
    sep = ""
  )
  cat(
    "Foreground proteins used: ",
    length(foreground),
    "\n",
    sep = ""
  )
  cat(
    "Common annotated background: ",
    length(universe),
    "\n",
    sep = ""
  )
  
  
  if (length(foreground) < MIN_GS_SIZE) {
    
    warning(
      label,
      ": fewer than ",
      MIN_GS_SIZE,
      " annotated foreground proteins; ORA skipped."
    )
    
    return(invisible(NULL))
  }
  
  ora <- clusterProfiler::enricher(
    gene = foreground,
    universe = universe,
    TERM2GENE = term2gene,
    TERM2NAME = term2name,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    minGSSize = MIN_GS_SIZE,
    maxGSSize = MAX_GS_SIZE
  )
  
  result <- as.data.frame(ora)
  
  write.csv(
    result,
    file.path(
      out_dir,
      "GO_BP_ORA_results.csv"
    ),
    row.names = FALSE
  )
  
  
  message(
    label,
    ": ",
    nrow(result),
    " enriched BP terms."
  )
  
  invisible(ora)
}



# RUN THE THREE ORAs

ora_midgut_specific <- run_bp_ora(
  "Midgut_specific",
  midgut_specific,
  common_background
)

ora_liver_specific <- run_bp_ora(
  "Liver_specific",
  liver_specific,
  common_background
)

ora_shared <- run_bp_ora(
  "Shared",
  shared_proteins,
  common_background
)

# MIDGUT-ONLY PLOT
p_midgut_specific <- enrichplot::dotplot(
  ora_midgut_specific,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = 5,
  label_format = 40
) +
  theme_bw() +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

print(p_midgut_specific)

ggsave(
  file.path(
    OUTDIR,
    "Midgut_specific",
    "GO_BP_ORA_dotplot.pdf"
  ),
  p_midgut_specific,
  width = 6,
  height = 3.8
)

ggsave(
  file.path(
    OUTDIR,
    "Midgut_specific",
    "GO_BP_ORA_dotplot.tiff"
  ),
  p_midgut_specific,
  width = 6,
  height = 3.8,
  dpi = 1200,
  compression = "lzw"
)

# LIVER-ONLY PLOT
p_liver_specific <- enrichplot::dotplot(
  ora_liver_specific,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = 5,
  label_format = 40
) +
  theme_bw() +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

print(p_liver_specific)

ggsave(
  file.path(
    OUTDIR,
    "Liver_specific",
    "GO_BP_ORA_dotplot.pdf"
  ),
  p_liver_specific,
  width = 6,
  height = 3.8
)

ggsave(
  file.path(
    OUTDIR,
    "Liver_specific",
    "GO_BP_ORA_dotplot.tiff"
  ),
  p_liver_specific,
  width = 6,
  height = 3.8,
  dpi = 1200,
  compression = "lzw"
)

# SHARED-PROTEIN PLOT
p_shared <- enrichplot::dotplot(
  ora_shared,
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count",
  showCategory = 5,
  label_format = 40
) +
  theme_bw() +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )

print(p_shared)

ggsave(
  file.path(
    OUTDIR,
    "Shared",
    "GO_BP_ORA_dotplot.pdf"
  ),
  p_shared,
  width = 6,
  height = 3.8
)

ggsave(
  file.path(
    OUTDIR,
    "Shared",
    "GO_BP_ORA_dotplot.tiff"
  ),
  p_shared,
  width = 6,
  height = 3.8,
  dpi = 1200,
  compression = "lzw"
)