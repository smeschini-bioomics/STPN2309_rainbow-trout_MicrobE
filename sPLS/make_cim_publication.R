library(mixOmics)

DIR <- "DAM-midgut_hPTM/CV10"

tuned_spls_digesta_10 <- readRDS(file.path(DIR, "tuned_spls.rds"))
final_spls_digesta_10 <- readRDS(file.path(DIR, "final_spls.rds"))
perf_spls_digesta_10  <- readRDS(file.path(DIR, "perf_spls.rds"))

stability_X <- readRDS(file.path(DIR, "stability_X.rds"))
stability_Y <- readRDS(file.path(DIR, "stability_Y.rds"))

pdf(file.path(DIR, "cim.pdf"), width = 7, height = 6)

cim(
  final_spls_digesta_10,
  comp = seq_len(min(2, final_spls_digesta_10$ncomp)),
  cutoff = 0.4,
  center = TRUE,
  scale = TRUE,
  transpose = TRUE,
  cluster = "both",
  row.cex = 1.5,
  col.cex = 1.8,
  margins = c(15, 20),
  lwid = c(1, 3),
  lhei = c(1, 4),
  keysize.label = 1.4
)

dev.off()

tiff(
  file.path(DIR, "cim.tiff"),
  width = 7,
  height = 6,
  units = "in",
  res = 1200,
  compression = "lzw",
  type = "cairo"
)

cim(
  final_spls_digesta_10,
  comp = seq_len(min(2, final_spls_digesta_10$ncomp)),
  cutoff = 0.4,
  center = TRUE,
  scale = TRUE,
  transpose = TRUE,
  cluster = "both",
  row.cex = 1.5,
  col.cex = 1.8,
  margins = c(15, 20),
  lwid = c(1, 3),
  lhei = c(1, 4),
  keysize.label = 1.4
)

dev.off()
