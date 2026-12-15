## Submission

normalblockr 1.1.0 is a minor release. Main changes since 1.0.0 (see NEWS.md):

* the fitting functions take the matrix of responses directly, and
  `normal_block_data()` prepares the data for several analyses;
* accessors and functions (`n_clusters()`, `clustering()`, `best_model()`,
  `pick_model()`, ...) to explore fitted objects, and new methods
  (`residuals()`, `nobs()`, methods for sequential fits and
  cross-validations);
* checks of the arguments of the exported functions, with informative error
  messages;
* documentation organized around the fitted objects; the generators of the
  R6 classes, which users never call, are no longer exported;
* missing values in the responses, assumed missing at random, handled by the
  mechanism of the zero-inflated models;
* a stopping rule of the (V)EM relative to the objective, a fix of the
  stopping rule used by the split and merge search, and a single, more
  robust stratification of the cross-validation folds and of the subsamples
  for stability selection; the fits can differ slightly from those of 1.0.0.

## Test environments

* local: Ubuntu 24.04, R-release, GCC (`R CMD check --as-cran`)
* win-builder: R-release (4.6.2), R-oldrelease (4.5.3) and R-devel
  (2026-12-14 r91093): Status OK.
* GitHub Actions: Ubuntu 26.04 (R-release, R-devel, R-oldrel-1), macOS 26
  arm64 (R-release), Windows Server 2025 (R-release)

## R CMD check results

0 errors | 0 warnings | 0 notes attributable to the package.

## Reverse dependencies

None.
