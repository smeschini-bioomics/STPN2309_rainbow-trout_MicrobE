library(microeco)
library(data.table)

# Settings
OUTDIR <- "ASV_matrices_for_MOFA"

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FREQ_FILTER <- 0.20
REL_ABUND_FILTER <- 0

# Load metadata
metadata <- fread(
  "STPN2309_metadata_all.tsv",
  data.table = FALSE
)

rownames(metadata) <- metadata[[1]]
metadata <- metadata[, -1, drop = FALSE]

# Load microbiota datasets
load("RData/16s_dataset_digesta.RData")
load("RData/16s_dataset_mucus.RData")

# Prepare ASV matrix for MOFA
prepare_mofa_microbiota <- function(mt, metadata, sample_id_col, compartment) {
  
  # Copy and tidy dataset
  mt <- mt$clone(deep = TRUE)
  mt$tidy_dataset()
  
  stopifnot(
    sample_id_col %in% colnames(metadata),
    all(rownames(mt$otu_table) %in% rownames(mt$tax_table))
  )
  
  # Filter ASVs
  mt$filter_taxa(
    rel_abund = REL_ABUND_FILTER,
    freq = FREQ_FILTER,
    include_lowest = TRUE,
    for_taxa_abund = FALSE
  )
  
  mt$tidy_dataset()
  
  # CLR transformation
  tmp <- trans_norm$new(dataset = mt)
  mt_clr <- tmp$norm(method = "clr")
  mt_clr$tidy_dataset()
  
  # Samples x ASVs
  mat <- t(as.matrix(mt_clr$otu_table))
  
  # Align taxonomy with ASV columns
  taxonomy <- as.data.frame(mt_clr$tax_table)
  taxonomy$ASV_ID <- rownames(taxonomy)
  
  stopifnot(
    setequal(colnames(mat), taxonomy$ASV_ID)
  )
  
  taxonomy <- taxonomy[colnames(mat), , drop = FALSE]
  
  stopifnot(
    identical(taxonomy$ASV_ID, colnames(mat))
  )
  
  # Identify the most specific available taxonomic annotation
  tax_ranks <- c(
    "Species", "Genus", "Family", "Order",
    "Class", "Phylum", "Kingdom"
  )
  
  tax_ranks <- intersect(tax_ranks, colnames(taxonomy))
  
  taxonomy$best_tax <- apply(
    taxonomy[, tax_ranks, drop = FALSE],
    1,
    function(x) {
      
      x <- trimws(as.character(x))
      x <- x[!is.na(x)]
      x <- x[x != ""]
      
      x <- x[
        !x %in% c(
          "k__", "p__", "c__", "o__",
          "f__", "g__", "s__"
        )
      ]
      
      x <- x[
        !grepl(
          "unclassified|uncultured|unknown|metagenome",
          x,
          ignore.case = TRUE
        )
      ]
      
      if (length(x) == 0) {
        return("Unclassified")
      }
      
      x[1]
    }
  )
  
  # Generate taxonomically informative ASV names
  taxonomy$ASV_best <- paste(
    taxonomy$best_tax,
    taxonomy$ASV_ID,
    sep = "|"
  )
  
  stopifnot(
    !anyDuplicated(taxonomy$ASV_ID),
    !anyDuplicated(taxonomy$ASV_best)
  )
  
  colnames(mat) <- taxonomy$ASV_best
  
  # Harmonize sample identifiers
  ids <- as.character(metadata[[sample_id_col]])
  valid <- !is.na(ids) & nzchar(ids)
  
  stopifnot(!anyDuplicated(ids[valid]))
  
  sample_map <- setNames(
    rownames(metadata)[valid],
    ids[valid]
  )
  
  new_names <- unname(sample_map[rownames(mat)])
  
  if (anyNA(new_names)) {
    print(rownames(mat)[is.na(new_names)])
    stop("Unmatched sample IDs in ", compartment)
  }
  
  stopifnot(!anyDuplicated(new_names))
  
  rownames(mat) <- new_names
  
  # Final validation
  stopifnot(
    is.matrix(mat),
    is.numeric(mat),
    all(is.finite(mat)),
    !anyDuplicated(rownames(mat)),
    !anyDuplicated(colnames(mat)),
    all(rownames(mat) %in% rownames(metadata)),
    identical(colnames(mat), taxonomy$ASV_best)
  )
  
  # Export final MOFA matrix
  saveRDS(
    mat,
    file.path(
      OUTDIR,
      paste0(compartment, "_ASVbest_sample_by_feature.rds")
    )
  )
  
  # Export taxonomy map
  cols_keep <- c(
    "ASV_ID", "ASV_best", "best_tax",
    "Kingdom", "Phylum", "Class",
    "Order", "Family", "Genus", "Species"
  )
  
  cols_keep <- intersect(cols_keep, colnames(taxonomy))
  
  write.table(
    taxonomy[, cols_keep, drop = FALSE],
    file.path(
      OUTDIR,
      paste0(compartment, "_ASV_best_taxonomy_map.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  
  cat(
    compartment, ":",
    nrow(mat), "samples x",
    ncol(mat), "ASVs\n"
  )
  
  return(mat)
}

# Digesta microbiota
digesta_microbiota <- prepare_mofa_microbiota(
  mt = mt_dig,
  metadata = metadata,
  sample_id_col = "SampleID_digesta_microbiota_PGTB",
  compartment = "digesta"
)

# Mucus microbiota
mucus_microbiota <- prepare_mofa_microbiota(
  mt = mt_mucus,
  metadata = metadata,
  sample_id_col = "SampleID_mucus_microbiota_PGTB",
  compartment = "mucus"
)

# Session information
writeLines(
  capture.output(sessionInfo()),
  file.path(OUTDIR, "sessionInfo.txt")
)