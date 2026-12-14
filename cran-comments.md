## Submission

normalblockr 1.1.0 is a minor release. It follows the review of the Journal
of Statistical Software submission describing the package, whose replication
code requires this version.

Main changes since 1.0.0 (see NEWS.md):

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
* a stopping rule of the (V)EM relative to the objective, and more robust
  subsamples for stability selection; the fits can differ slightly from
  those of 1.0.0.

## Test environments

* local: Ubuntu 24.04, R-release, GCC (`R CMD check --as-cran`)
* win-builder: R-release (4.6.2), R-oldrelease (4.5.3), R-devel (2026-12-10
  r91053). R-oldrelease: Status OK. R-release and R-devel: 1 NOTE, a timeout
  reaching www.gnu.org from the license badge of the README; the badge now
  links to the CRAN copy of the license.
* GitHub Actions: Ubuntu 26.04 (R-release, R-devel, R-oldrel-1), macOS 26
  arm64 (R-release), Windows Server 2025 (R-release)

## R CMD check results

0 errors | 0 warnings | 0 notes attributable to the package.

## Reverse dependencies

None.
