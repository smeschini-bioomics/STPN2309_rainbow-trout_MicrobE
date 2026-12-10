suppressPackageStartupMessages({
  library(eulerr)
  library(grid)
})

# Edit this path if the RDS files are stored elsewhere.
MIDGUT_FILE <- "midgut_proteome_filtered.rds"
LIVER_FILE  <- "liver_proteome_filtered.rds"

ANALYSIS_OUTDIR <- "proteome_analysis"
EULER_OUTDIR <- file.path(ANALYSIS_OUTDIR, "Euler_diagram")
dir.create(EULER_OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Read and validate the matrices.
midgut <- readRDS(MIDGUT_FILE)
liver  <- readRDS(LIVER_FILE)

validate_proteome <- function(x, label) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop(label, " input must be a matrix or data.frame.")
  }
  x <- as.matrix(x)
  if (!is.numeric(x)) stop(label, " input must contain numeric abundance values.")
  if (is.null(colnames(x)) || anyNA(colnames(x)) || any(colnames(x) == "")) {
    stop(label, " matrix must have protein identifiers as column names.")
  }
  if (anyDuplicated(colnames(x))) {
    stop(label, " matrix has duplicated protein column names; resolve these first.")
  }
  x
}

midgut <- validate_proteome(midgut, "Midgut")
liver  <- validate_proteome(liver, "Liver")


# Protein repertoires retained after preprocessing
protein_sets <- list(
  Midgut = colnames(midgut),
  Liver  = colnames(liver)
)

if (!length(protein_sets$Midgut) || !length(protein_sets$Liver)) {
  stop("At least one tissue has no detected proteins under the selected rule.")
}

# Region counts and percentages of the union of detected proteins.
midgut_only <- setdiff(protein_sets$Midgut, protein_sets$Liver)
liver_only  <- setdiff(protein_sets$Liver, protein_sets$Midgut)
shared      <- intersect(protein_sets$Midgut, protein_sets$Liver)
union_n     <- length(union(protein_sets$Midgut, protein_sets$Liver))

count_regions <- c(
  Midgut_only = length(midgut_only),
  Shared = length(shared),
  Liver_only = length(liver_only)
)
numratio <- count_regions / union_n

summary_table <- data.frame(
  Region = names(count_regions),
  Protein_count = as.integer(count_regions),
  Percent_of_union = round(100 * as.numeric(numratio), 2),
  row.names = NULL
)
print(summary_table)

fit <- euler(protein_sets)
fills <- c(
  Midgut = "#4878B8",
  Liver  = "#A64D85"
) # Midgut, Liver

draw_euler <- function() {
  p <- plot(
    fit,
    fills = fills,
    alpha = 0.6,
    quantities = list(type = "counts", cex = 3.2),
    labels = list(cex = 3),
    shape = "ellipse",
    edges = TRUE
  )
  
  print(p)
  
  grid::grid.text(
    "Detected proteins: Midgut vs Liver",
    x = 0.5, y = 0.97,
    gp = grid::gpar(fontsize = 22, fontface = "bold")
  )
  
  ratio_text <- paste(
    paste0(names(numratio), ": ", sprintf("%.2f%%", 100 * numratio)),
    collapse = "   |   "
  )
  
  grid::grid.text(
    paste0("Numratio (% of detected protein union): ", ratio_text),
    x = 0.5, y = 0.06,
    gp = grid::gpar(fontsize = 10)
  )
}

tiff(
  file.path(EULER_OUTDIR, "Euler_midgut_vs_liver_proteins.tiff"),
  width = 7, height = 5, units = "in", res = 1200, compression = "lzw"
)
grid::grid.newpage()
draw_euler()
dev.off()

pdf(file.path(EULER_OUTDIR, "Euler_midgut_vs_liver_proteins.pdf"),
    width = 7, height = 5)
grid::grid.newpage()
draw_euler()
dev.off()

# Save region protein IDs and summary for inspection/reproducibility.
write.csv(summary_table,
          file.path(EULER_OUTDIR, "Euler_midgut_vs_liver_summary.csv"),
          row.names = FALSE)
write.csv(data.frame(
  Region = c(rep("Midgut_only", length(midgut_only)),
             rep("Shared", length(shared)),
             rep("Liver_only", length(liver_only))),
  Protein = c(midgut_only, shared, liver_only)
), file.path(EULER_OUTDIR, "Euler_midgut_vs_liver_protein_ids.csv"),
row.names = FALSE)