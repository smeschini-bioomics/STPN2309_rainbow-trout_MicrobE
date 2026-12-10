# Sparse partial least squares integration

Explore associations between digesta microbiota and midgut histone PTMs.

## Required inputs

Use the files referenced by the scripts below. Processed data and main generated outputs are available in the repository.

## Software

R packages referenced in the code: `BiocParallel`, `mixOmics`.

See accompanying `sessionInfo.txt` or `session_info.txt` files where available for recorded R/package versions.

## Workflow

Run `digesta_10folds.R` before `make_cim_publication.R`; the latter requires the fitted objects.

| Script | Purpose |
|---|---|
| [`digesta_10folds.R`](digesta_10folds.R) | Tune and fit canonical sPLS, assess repeated cross-validation and selection stability |
| [`make_cim_publication.R`](make_cim_publication.R) | Produce publication clustered image map from fitted sPLS objects |

## Analytical settings

Intersect and align samples, remove zero-variance features, use NIPALS imputation when required. Canonical sPLS with scaling; tune up to four components using correlation and 10-fold CV repeated 100 times, then assess performance with the same CV settings. Feature stability threshold 0.7; seed 42. `MulticoreParam` may need a different backend on Windows.
