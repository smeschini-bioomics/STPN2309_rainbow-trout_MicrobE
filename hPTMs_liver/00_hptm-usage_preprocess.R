library(hptmUsage)
library(QFeatures)
library(SummarizedExperiment)
library(Biostrings)
library(dplyr)



# IMPORT PROGENESIS DATA AND EDITED METADATA
pe <- readProgenesis(
  "progenesis_final_output/260418_TroutLiver_Rank3_raw_ab.csv",
  generate_metadata = "./metadata.csv"
)

pe <- replaceColData(pe, "./metadata.csv")

stopifnot(
  is.logical(pe$include),
  !anyNA(pe$include),
  !anyNA(pe$original_name)
)
# Retain samples selected in metadata
keep <- pe$include

cat("Samples retained:", sum(keep),
    "| Excluded:", sum(!keep), "\n")

pe <- pe[, keep]


ncol(pe[["precursorRaw"]])

# MAKE MAFFT AVAILABLE
mafft_dir <- "C:/Program Files (x86)/mafft-win"
stopifnot(file.exists(file.path(mafft_dir, "mafft.bat")))
Sys.setenv(
  PATH = paste(
    mafft_dir,
    Sys.getenv("PATH"),
    sep = .Platform$path.sep
  )
)

# PREPARE FEATURE IDENTIFIERS FOR MATCHING
rd <- rowData(pe[["precursorRaw"]])
rd$original_feature_id <- rownames(pe[["precursorRaw"]])
rowData(pe[["precursorRaw"]]) <- rd

# Workaround for matchHistones() row-index joining
rownames(pe[["precursorRaw"]]) <- as.character(
  seq_len(nrow(pe[["precursorRaw"]]))
)

# LOAD RUBEN'S REFERENCE HISTONE SEQUENCES
aligned_histones <- hptmUsage::alignHistones()

# MATCH HISTONES AND INSPECT UNMATCHED PEPTIDES
pe_mapped_all <- hptmUsage::matchHistones(
  object = pe,
  matching_subject = aligned_histones$unaligned,
  i = "precursorRaw",
  drop_ambiguous = FALSE
)

# Extract annotations
rd_check <- as.data.frame(
  rowData(pe_mapped_all[["precursorRaw"]])
)


# SUMMARIZE MATCHING
matches <- rd_check |>
  distinct(
    sequence,
    description,
    histone,
    histone_family,
    ambiguous_match
  )

cat("\n=== MATCHING BY ORIGINAL DESCRIPTION ===\n")
print(
  with(matches, table(description, Matched = histone))
)
cat("\n=== MATCHING SUMMARY ===\n")
print(
  rd_check |>
    distinct(sequence, histone) |>
    summarise(
      N_sequences = n(),
      Matched_percent = round(100 * mean(histone), 1)
    )
)

# INSPECT UNMATCHED PEPTIDES
unmatched <- rd_check |>
  filter(!histone) |>
  distinct(
    sequence,
    protein,
    description
  ) |>
  arrange(description, sequence)

cat("\n=== UNMATCHED PEPTIDES ===\n")

print(unmatched, row.names = FALSE)

# INSPECT AMBIGUOUS PEPTIDES
ambiguous <- rd_check |>
  filter(ambiguous_match) |>
  distinct(
    sequence,
    description,
    histone_family,
    ambiguous_match
  ) |>
  arrange(histone_family, sequence)

cat("\n=== AMBIGUOUS PEPTIDES ===\n")

print(ambiguous, row.names = FALSE)

# REMOVE UNMATCHED HISTONE PRECURSORS
n_before <- nrow(pe_mapped_all[["precursorRaw"]])

pe_mapped_all <- QFeatures::filterFeatures(
  pe_mapped_all,
  ~ histone == TRUE,
  i = "precursorRaw",
  keep = TRUE
)

cat(
  "\nUnmatched precursor features removed:",
  n_before - nrow(pe_mapped_all[["precursorRaw"]]),
  "\n"
)

# VERIFY FINAL MATCHING
rd <- as.data.frame(
  rowData(pe_mapped_all[["precursorRaw"]])
)

stopifnot(
  all(rd$histone),
  !anyNA(rd$histone_family)
)

cat("\n=== FINAL HISTONE FAMILY DISTRIBUTION ===\n")

print(table(rd$histone_family))

cat("\n=== AMBIGUOUS PRECURSORS RETAINED ===\n")

print(
  rd |>
    filter(ambiguous_match) |>
    count(histone_family, name = "N_precursors")
)

# FIX processMods() INITIALIZATION BUG
processMods_fixed <- methods::getMethod(
  "processMods",
  signature = c("SummarizedExperiment", "list"),
  where = asNamespace("hptmUsage")
)

method_code <- deparse(body(processMods_fixed))

insert_at <- grep(
  "dups <- duplicated(rownames(object))",
  method_code,
  fixed = TRUE
)

stopifnot(length(insert_at) == 1L)

method_code <- append(
  method_code,
  c(
    "mask <- rep(TRUE, nrow(object))",
    "mat <- SummarizedExperiment::assay(object)"
  ),
  after = insert_at - 1L
)

body(processMods_fixed) <- parse(
  text = paste(method_code, collapse = "\n")
)[[1]]


mapped_se_all <- processMods_fixed(
  object = pe_mapped_all[["precursorRaw"]],
  msa = aligned_histones,
  mod_format = "progenesis_sw",
  
  # Do not introduce pseudo-unmodified lysines
  unmods = NULL,
  
  # Preserve all original modifications
  strip_mods = NULL,
  
  # Standardize modifications using Ruben's implementation
  rename_mods = list(
  "Ac"    ~ "ac",
  "Bu"    ~ "bu",
  "Cr"    ~ "cr",
  "Deam"  ~ "deam",
  "Fo"    ~ "fo",
  "Lac"   ~ "la",
  "Me"    ~ "me1",
  "MeTMA" ~ "me1",
  "Me2"   ~ "me2",
  "Me3"   ~ "me3",
  "Ox"    ~ "ox",
  "Prop"  ~ "pro"),
  duplicates = "max")

# PREPARE FINAL PTM ANNOTATIONS
rd <- rowData(mapped_se_all)

# PTMs are already standardized by processMods()
rd$mods_ref_final <- as.character(rd$mods_ref)

# Identify genuinely unmodified precursors
unmodified <- is.na(rd$mods) |
  trimws(as.character(rd$mods)) == ""

rd$mods_ref_final[
  is.na(rd$mods_ref_final) & unmodified
] <- "unmodified"

rowData(mapped_se_all) <- rd

# VERIFY ANNOTATIONS
annotation_check <- as.data.frame(
  rowData(mapped_se_all)
) %>%
  select(
    sequence,
    charge,
    mods,
    precursor,
    mods_ref,
    mods_ref_final
  ) %>%
  distinct()

print(annotation_check, row.names = FALSE)

# Verify no duplicate precursor identifiers
stopifnot(
  !anyDuplicated(rownames(mapped_se_all))
)

# UPDATE QFEATURES OBJECT
pe_processed_all <- QFeatures::replaceAssay(
  pe_mapped_all,
  mapped_se_all,
  i = "precursorRaw"
)
pe <- pe_processed_all

# EXPORT ALL RETAINED PRECURSORS AND RAW ABUNDANCES
se <- pe_processed_all[["precursorRaw"]]
rd <- as.data.frame(rowData(se))
mat <- assay(se)

# Restore original Progenesis sample names
metadata <- as.data.frame(colData(pe_processed_all))

idx <- match(colnames(mat), rownames(metadata))
stopifnot(!anyNA(idx))

colnames(mat) <- as.character(metadata$original_name[idx])

export <- data.frame(
  Feature = rd$original_feature_id,
  Precursor = rownames(se),
  Protein = rd$protein,
  Description = rd$description,
  Sequence = rd$sequence,
  Charge = rd$charge,
  Mass = rd$mass,
  "m/z" = rd$m_z,
  "Retention time (min)" = rd$retention_time_min,
  "Variable modifications ([position] description)" = rd$mods,
  Histone_matched = rd$histone,
  Histone_family = rd$histone_family,
  Histone_group = rd$histone_group,
  Ambiguous_match = rd$ambiguous_match,
  PTM_peptide_positions = rd$mods_pep,
  PTM_variant_positions = rd$mods_var,
  PTM_reference_positions = rd$mods_ref,
  PTM_reference_final = rd$mods_ref_final,
  mat,
  check.names = FALSE,
  row.names = NULL
)

dir.create(
  "input_files",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  export,
  "01_input_files/20261020_TroutLiver_precursors_raw_curated_PTMmapped.csv",
  row.names = FALSE,
  na = ""
)

