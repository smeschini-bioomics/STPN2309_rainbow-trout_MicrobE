library(mixOmics)
library(BiocParallel)

set.seed(42)

BPPARAM <- MulticoreParam(
  workers = max(1L, parallel::detectCores() - 1L),
  RNGseed = 42
)

DIR <- "DAM-midgut_hPTM/CV10"
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)

# LOAD DATA
hptm_object <- readRDS("H3_H4_midgut_batch_corrected_limma.rds")

X_hPTM <- as.matrix(hptm_object$ptm_batch_corrected_limma)
Y_digesta <- as.matrix(readRDS("digesta_ASVbest_sample_by_feature.rds"))

storage.mode(X_hPTM) <- "numeric"
storage.mode(Y_digesta) <- "numeric"

common_digesta <- intersect(rownames(X_hPTM), rownames(Y_digesta))

X_hPTM <- X_hPTM[common_digesta, , drop = FALSE]
Y_digesta <- Y_digesta[common_digesta, , drop = FALSE]

stopifnot(identical(rownames(X_hPTM), rownames(Y_digesta)))

# Remove zero-variance features
X_hPTM <- X_hPTM[, apply(X_hPTM, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
Y_digesta <- Y_digesta[, apply(Y_digesta, 2, sd, na.rm = TRUE) > 0, drop = FALSE]

# Imputation
X_imp_digesta <- if (anyNA(X_hPTM)) {
  impute.nipals(X_hPTM, ncomp = min(10, nrow(X_hPTM) - 1, ncol(X_hPTM)))
} else X_hPTM

Y_imp_digesta <- if (anyNA(Y_digesta)) {
  impute.nipals(Y_digesta, ncomp = min(10, nrow(Y_digesta) - 1, ncol(Y_digesta)))
} else Y_digesta

dimnames(X_imp_digesta) <- dimnames(X_hPTM)
dimnames(Y_imp_digesta) <- dimnames(Y_digesta)

# TUNING
test_keepX <- seq_len(ncol(X_imp_digesta))
test_keepY <- c(
  5, 10, 15, 20, 25, 30, 35, 40, 45, 50,
  60, 70, 80, 90, 100
)
test_keepY <- test_keepY[test_keepY <= ncol(Y_imp_digesta)]

# Tuning
tuned_spls_digesta_10 <- tune.spls(
  X = X_imp_digesta,
  Y = Y_imp_digesta,
  ncomp = 4,
  test.keepX = test_keepX,
  test.keepY = test_keepY,
  mode = "canonical",
  measure = "cor",
  validation = "Mfold",
  folds = 10,
  nrepeat = 100,
  progressBar = TRUE,
  BPPARAM = BPPARAM,
  scale = TRUE
)

saveRDS(tuned_spls_digesta_10, file.path(DIR, "tuned_spls.rds"))

plot(tuned_spls_digesta_10)
tuned_spls_digesta_10$choice.ncomp
tuned_spls_digesta_10$choice.keepX
tuned_spls_digesta_10$choice.keepY

# Final model
optimal_ncomp <- tuned_spls_digesta_10$choice.ncomp

final_spls_digesta_10 <- spls(
  X = X_imp_digesta,
  Y = Y_imp_digesta,
  ncomp = optimal_ncomp,
  keepX = tuned_spls_digesta_10$choice.keepX[seq_len(optimal_ncomp)],
  keepY = tuned_spls_digesta_10$choice.keepY[seq_len(optimal_ncomp)],
  mode = "canonical",
  scale = TRUE
)

saveRDS(final_spls_digesta_10, file.path(DIR, "final_spls.rds"))

final_spls_digesta_10$prop_expl_var
diag(cor(
  final_spls_digesta_10$variates$X,
  final_spls_digesta_10$variates$Y
))

# Performance
perf_spls_digesta_10 <- perf(
  final_spls_digesta_10,
  validation = "Mfold",
  folds = 10,
  nrepeat = 100,
  progressBar = TRUE,
  BPPARAM = BPPARAM
)

saveRDS(perf_spls_digesta_10, file.path(DIR, "perf_spls.rds"))

# Stability
stability_X <- lapply(seq_len(optimal_ncomp), function(i) {
  selected <- selectVar(final_spls_digesta_10, comp = i)$X$name
  sort(perf_spls_digesta_10$features$stability.X[[i]][selected], decreasing = TRUE)
})

stability_Y <- lapply(seq_len(optimal_ncomp), function(i) {
  selected <- selectVar(final_spls_digesta_10, comp = i)$Y$name
  sort(perf_spls_digesta_10$features$stability.Y[[i]][selected], decreasing = TRUE)
})

saveRDS(stability_X, file.path(DIR, "stability_X.rds"))
saveRDS(stability_Y, file.path(DIR, "stability_Y.rds"))

stability_summary <- data.frame(
  Component = seq_len(optimal_ncomp),
  Selected_hPTMs = lengths(stability_X),
  Stable_hPTMs = sapply(stability_X, function(x) sum(x >= 0.7, na.rm = TRUE)),
  Selected_ASVs = lengths(stability_Y),
  Stable_ASVs = sapply(stability_Y, function(x) sum(x >= 0.7, na.rm = TRUE))
)

print(stability_summary)

write.csv(stability_summary, file.path(DIR, "stability_summary.csv"),
          row.names = FALSE)


# Stability plots
pdf(file.path(DIR, "hPTM_stability.pdf"), width = 18, height = 8)
par(mfrow = c(1, optimal_ncomp), mar = c(12, 4, 3, 1))

for (i in seq_len(optimal_ncomp)) {
  barplot(stability_X[[i]], las = 2, ylim = c(0, 1),
          ylab = "Selection stability",
          main = paste("hPTM - component", i),
          col = "#56B4E9", cex.names = 0.7)
  abline(h = 0.7, lty = 2, col = "red")
}
dev.off()

pdf(file.path(DIR, "ASV_stability.pdf"), width = 18, height = 8)
par(mfrow = c(1, optimal_ncomp), mar = c(14, 4, 3, 1))

for (i in seq_len(optimal_ncomp)) {
  barplot(stability_Y[[i]], las = 2, ylim = c(0, 1),
          ylab = "Selection stability",
          main = paste("ASV - component", i),
          col = "#E69F00", cex.names = 0.6)
  abline(h = 0.7, lty = 2, col = "red")
}
dev.off()