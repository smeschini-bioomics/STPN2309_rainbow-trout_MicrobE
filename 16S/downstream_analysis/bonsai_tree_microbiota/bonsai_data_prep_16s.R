# ============================================================
# Joint DAM + MAM Bonsai input
# ============================================================

digesta <- readRDS("input_files/digesta_ASVbest_sample_by_feature.rds")
mucus   <- readRDS("input_files/mucus_ASVbest_sample_by_feature.rds")
meta    <- readRDS("metadata_for_omics_data.rds")

digesta <- as.matrix(digesta)
mucus   <- as.matrix(mucus)

# ------------------------------------------------------------
# 1. Put DAM and MAM in the same ASV feature space
#    using the UNION of ASVs
# ------------------------------------------------------------

all_asvs <- union(colnames(digesta), colnames(mucus))

DAM <- matrix(
  0,
  nrow = nrow(digesta),
  ncol = length(all_asvs),
  dimnames = list(rownames(digesta), all_asvs)
)

MAM <- matrix(
  0,
  nrow = nrow(mucus),
  ncol = length(all_asvs),
  dimnames = list(rownames(mucus), all_asvs)
)

DAM[, colnames(digesta)] <- digesta
MAM[, colnames(mucus)]   <- mucus


# ------------------------------------------------------------
# 2. Unique sample IDs for Bonsai
# ------------------------------------------------------------

dam_ids <- rownames(DAM)
mam_ids <- rownames(MAM)

rownames(DAM) <- paste0(dam_ids, "_DAM")
rownames(MAM) <- paste0(mam_ids, "_MAM")


# ------------------------------------------------------------
# 3. Combine compartments
# ------------------------------------------------------------

x <- rbind(DAM, MAM)

cat(
  nrow(x), "samples x",
  ncol(x), "ASVs\n"
)


# ------------------------------------------------------------
# 4. Export Bonsai files
# ------------------------------------------------------------

out <- "bonsai_input/gut_compartments"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

write.table(
  t(x),
  file.path(out, "features.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

writeLines(
  rownames(x),
  file.path(out, "cellID.txt")
)

writeLines(
  colnames(x),
  file.path(out, "geneID.txt")
)


# ============================================================
# 5. Scout metadata
# ============================================================

ids <- rownames(meta$metadata)

metadata <- data.frame(
  original_cellID = ids,
  meta$metadata,
  meta$host_traits[ids, , drop = FALSE],
  meta$Liver_DNA_methylation[ids, , drop = FALSE],
  check.names = FALSE
)

# DAM
annot_DAM <- metadata[
  match(dam_ids, metadata$original_cellID),
]

annot_DAM$cellID <- paste0(dam_ids, "_DAM")
annot_DAM$Compartment <- "DAM"

# MAM
annot_MAM <- metadata[
  match(mam_ids, metadata$original_cellID),
]

annot_MAM$cellID <- paste0(mam_ids, "_MAM")
annot_MAM$Compartment <- "MAM"


# Combine
annotation <- rbind(
  annot_DAM,
  annot_MAM
)

annotation <- annotation[
  ,
  c(
    "cellID",
    "Compartment",
    setdiff(
      colnames(annotation),
      c("cellID", "Compartment")
    )
  )
]


# ------------------------------------------------------------
# 6. Check correspondence
# ------------------------------------------------------------

stopifnot(
  all(rownames(x) %in% annotation$cellID)
)

print(table(annotation$Compartment))


# ------------------------------------------------------------
# 7. Save Scout annotation
# ------------------------------------------------------------

annot_out <- "bonsai_annotations/gut_compartments"

dir.create(
  annot_out,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  annotation,
  file.path(annot_out, "metadata.csv"),
  row.names = FALSE,
  quote = FALSE
)
