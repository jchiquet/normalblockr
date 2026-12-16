# Changelog

## normalblockr (development version)

### New features

- [`zero_probabilities()`](https://jchiquet.github.io/normalblockr/reference/zero_probabilities.md)
  gives the probabilities of zero of a zero-inflated model or
  collection, at the observations or at new zero-inflation covariates,
  and `coef(type = "zero")` the coefficients of their logistic
  regressions.

### Breaking changes

- The initial clusterings `"ward2"`, `"spectral"` and `"best_of_inits"`
  of `NB_control(clustering_init = )` are removed: `kmeans` followed by
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
  the default, reaches the best fits or fits close to them in both
  families, on simulated and real data. These values now fall back to
  `"kmeans"` with a warning. `"sbm"` and a clustering given by the user
  remain. The `best_of_inits()` method of the models is removed.

### Bug fixes

- The `kmeans` initialization no longer stops when the variables take
  fewer distinct values than the number of clusters, as all-zero
  residuals of zero-inflated variables can; it falls back to a
  hierarchical clustering.

- When Y is rescaled (the default of variance-block models), the
  standard deviations of a zero-inflated model now leave out the zeros,
  as its Gaussian part does. They included them, so that the scale of a
  variable mostly reflected its proportion of zeros, and the values
  standing for the zeros given through `zeros` changed the fit
  ([\#103](https://github.com/jchiquet/normalblockr/issues/103)).

### Minor improvements

- The heuristic mode of variance-block models
  (`NB_control(heuristic = TRUE)`) estimates the variance specific to
  each variable and the covariance between clusters by moments. The
  covariance between two clusters is the mean covariance between their
  variables, their variances left out, and the specific variance of a
  variable is what remains of its residual variance. It took the whole
  residual variance, which also contains the variance of the cluster.
  The starting values of the (V)EM are unchanged.

- The warning of [`print()`](https://rdrr.io/r/base/print.html) on a
  collection over q whose deviance increases with q now also names, for
  the models fitted on an ELBO, more clusters than the data support: the
  gap between the ELBO and the log-likelihood grows with q. A new
  `variational` field tells these models.

### Documentation

- The zero-inflated vignette is rewritten. It presents the zero-inflated
  variant as a two-part model, fits the log-biomasses of `onema` with
  their zeros given apart, lets the probabilities of zero depend on
  temperature, and shows that the zeros coded as missing values give the
  same clustering.

## normalblockr 1.1.0

CRAN release: 2026-12-15

### New features

- The fitting functions take the responses directly, with a new `X`
  argument;
  [`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md)
  prepares the data for several analyses.
- Accessors for fitted objects:
  [`n_clusters()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`clustering()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`memberships()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`cluster_sizes()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`n_edges()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`criteria()`](https://jchiquet.github.io/normalblockr/reference/accessors.md);
  and functions for the R6 methods meant for users:
  [`best_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
  [`pick_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
  [`latent_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md),
  [`plot_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md),
  [`within_block_correlations()`](https://jchiquet.github.io/normalblockr/reference/within_block_correlations.md),
  [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md).
- New methods: [`residuals()`](https://rdrr.io/r/stats/residuals.html)
  and [`nobs()`](https://rdrr.io/r/stats/nobs.html) for models;
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) for collections;
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) and
  [`stage()`](https://jchiquet.github.io/normalblockr/reference/stage.md)
  for sequential fits;
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) for cross-validations;
  [`print()`](https://rdrr.io/r/base/print.html) for `NormalBlockData`.
- Y may have missing values (missing at random), handled as the zeros of
  the zero-inflated models.
- The exported functions check their arguments before fitting.

### Bug fixes

- [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  fitted its candidates with the stopping rule of 1.0.0, whatever
  [`NB_control()`](https://jchiquet.github.io/normalblockr/reference/NB_control.md)
  said.
- An unknown clustering into as many clusters as variables failed.
- [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
  failed with a category of the design observed once; it now says so,
  and checks `folds`.

### Changes

- [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md)
  takes new responses as a matrix, with `X`.

- Rows of Y without any observed value are dropped, with a warning.

- With missing values, the penalties of the criteria count the observed
  entries of Y only.

- The folds of
  [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
  and the subsamples of
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  share one stratification, which changes their draws for a given seed.

- The (V)EM stops on the increment of the objective relative to the
  objective (`NB_control(convergence = )`), with `threshold = 1e-8` by
  default, `1e-7` for a penalized network. `convergence = "absolute"`
  with `threshold = 1e-4` gives the rule of 1.0.0.

- The subsamples of
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  are stratified on a categorical design and redrawn when unusable,
  which made the fit fail.

- Both changes can slightly change the fits of 1.0.0.

- The generators of the R6 classes of models and collections and
  [`get_model()`](https://jchiquet.github.io/normalblockr/reference/get_model.md)
  are no longer exported. `NormalBlockData` still is.

- The documentation is organized around the fitted objects
  ([`?normal_block_models`](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md),
  [`?normal_block_collections`](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md),
  [`?model_methods`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)…).

## normalblockr 1.0.0

CRAN release: 2026-11-23

### Changes of default behavior since 0.3.0

Users of 0.3.0 will see different results on the same calls:

- **Model-selection criteria.** The BIC charges each group of parameters
  the log of the number of independent observations informing it
  (Daudin, Picard & Robin, 2008; Keribin et al., 2015), instead of
  `log(n)` for all: the cluster proportions `log(p)`, the mean-block
  cluster profiles and a spherical noise variance `log(n * p)`, the rest
  `log(n)`. The ICL completes the partition only (Biernacki, Celeux &
  Govaert, 2000), `ICL = BIC + 2 * entropy` with
  `entropy = -sum(tau * log(tau))`, so that it equals the BIC for a
  known clustering in both families. The EBIC of mean-block models
  counts its edges among the p variables (it used q). The selected
  number of clusters can change.
- **Rescaling of Y depends on the model family.**
  `NormalBlockData$new()` gains `scale = NULL` as its default:
  variance-block models keep rescaling each column of Y by its standard
  deviation, mean-block models no longer do (rescaling breaks the mean
  profile shared within a block). `TRUE` or `FALSE` forces either for
  both families.
- **One initialization for both families, followed by
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md).**
  The default `clustering_init` is `"kmeans"` for both families (it was
  `"ward2"` for variance-block models), and collections over a range of
  q are polished by the split and merge search of
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  after their cold-started fit (`NB_control(refine = TRUE)`; `FALSE`
  restores the former behavior). `"ward2"` remains a good choice for
  zero-inflated abundances.
- **SQUAREM off for mean-block models with a diagonal or spherical
  Sigma.** Their EM is exact and converges in a few dozen iterations, so
  the extrapolations only cost time. `NB_control(acceleration = NULL)`,
  the new default, keeps SQUAREM for variance-block models and
  full-Sigma mean-block models; `TRUE` or `FALSE` forces it.
- **Extractors on the original scale of Y, with names.**
  [`coef()`](https://rdrr.io/r/stats/coef.html) of variance-block models
  returns B on the original scale of Y (it returned it on the rescaled
  scale of the fit, unlike
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html)), and so does
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) for the p x p
  covariance of mean-block models. Quantities defined per cluster
  (variance-block [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  mean-block [`coef()`](https://rdrr.io/r/stats/coef.html)) stay on the
  scale of the fit. [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`latent_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
  keep the names of the variables and covariates, and name the clusters
  `Cluster_1`, … (also in the network plots and the StARS stability
  path).

### New features

- **Held-out log-likelihood and cross-validation.**
  `heldout_loglik(newdata)` on every fitted model gives the exact
  log-likelihood of new observations at the fitted parameters and the
  MAP partition, on Y’s original scale (for variance-block models, the
  marginal over the latent W, with q x q matrices only).
  [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
  computes the K-fold cross-validated log-likelihood of a collection
  over q, a penalty-free criterion that compares families, shapes of
  Sigma and scalings on the same footing, and selects q by the
  one-standard-error rule; it has
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
- **StARS for mean-block sparsity paths.** `get_best_model("StARS")` and
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  apply to both families, the clustering being held fixed on the
  subsamples.
- **Sequential fits from a fitted mean-block model.**
  [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md)
  accepts, as `blocks_mean`, a mean-block model or collection already
  fitted on the same data, which is then not refitted.
- **Diagnostics.**
  [`within_block_correlations()`](https://jchiquet.github.io/normalblockr/reference/within_block_correlations.md)
  compares, for each block of a variance-block model, the empirical
  correlations of the residuals with the positive correlation the model
  implies: a block holding anticorrelated variables, typically from a
  known clustering taken from an annotation, is misspecified.
  Collections over q gain a `deviance_violations` field (values of q
  whose deviance exceeds the previous one, a sign of a poor local
  optimum), reported by [`print()`](https://rdrr.io/r/base/print.html).
- **Split rules in
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md).**
  [`split()`](https://rdrr.io/r/base/split.html) gains a `rule` argument
  and
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  / `candidates_split()` a `split_rule` one: `"kmeans"` (a 2-means on
  the members’ residuals or least-squares trajectories, the default for
  the variance-block family) or `"noise"` (a cut at the median of the
  noise variances, the default for the mean-block family).
  Variance-block merge candidates are ranked by the signed correlation
  between the latent block signals, since a block can only gather
  positively co-varying variables.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
  collections of models: the criteria against q or the penalty, or a
  heatmap over both (it wraps the collections’ `$plot()`). The model
  selected by each criterion is marked on its curve and labeled with the
  criterion and the selected q or penalty, so that it is clear which
  dashed line belongs to which criterion.
- New fields `penalty_terms` and `penalty` (the BIC penalty, group by
  group), `NormalBlockData$for_family()` (the data a family is fitted
  on), `NormalBlockData$subset()` and `$Y_original`, and
  `sparsity_details` on mean-block sparsity paths.
- The graphical lasso (`src/graphical_lasso.h`) is shared verbatim with
  PLNmodels. It solves the problem scaled to a unit diagonal, which
  makes it converge on covariances whose variances span orders of
  magnitude, shifts an indefinite precision matrix on its diagonal
  (keeping its support), detects limit cycles and can be interrupted.
  `graphical_lasso_fit()` also returns `status`, `delta` and `shift`.

### Bug fixes

- StARS: the subsample paths reuse the collection’s penalties (they
  derived their own grid from each subsample, so the selection
  probabilities were filed under penalties that had not produced them),
  and keep the zero-inflation design `X0` and the `scale` request.
- [`plot_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
  computes the layout without the signed edge weights, so that
  force-directed layouts such as
  [`igraph::layout_with_fr`](https://r.igraph.org/reference/layout_with_fr.html)
  work; `layout` may also be a matrix of coordinates. Mean-block
  networks are labeled with the variable names.
- `model_par` exposes the cluster proportions `alpha` of mean-block
  models with an unknown clustering, and `B0` of zero-inflated
  mean-block models, as in the variance-block family.
- `NB_control(clustering_init = "best_of_inits")` with a known
  clustering crashed: the known clustering is now simply fitted.
- A sparsity path of variance-block models failed when
  `sparsity_weights` left some pairs unpenalized; such pairs are now
  ignored by the default penalty grid.
- A constant column of Y made the variance-block fit diverge, and
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  then failed: `NormalBlockData$new()` now refuses such columns, naming
  them
  ([`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
  names the fold where it happens). A split or merge candidate whose fit
  fails is discarded by
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  instead of aborting it.
- [`generate_normal_block_var_data()`](https://jchiquet.github.io/normalblockr/reference/generate_normal_block_var_data.md)
  and
  [`generate_normal_block_mean_data()`](https://jchiquet.github.io/normalblockr/reference/generate_normal_block_mean_data.md)
  honor `alpha`, and could put a variable in two clusters when the first
  draw left a cluster empty. Data simulated for a given seed are
  unchanged otherwise.
- StARS subsamples keep an explicit `zeros` mask and the formula.
- A collection over an unsorted range of q is ordered by q.
- Known clusterings are checked to have one row per variable.
- StARS on a variance-block sparsity path with an unknown clustering
  failed when the least penalized model had a nearly empty cluster: an
  initial clustering given as probabilities now only needs some mass in
  every cluster.
- Zero-inflated models with a spherical noise start from the spherical
  estimate of the noise variance, pooled over the non-zero cells (the
  variance-block ones started from per-variable variances).

### Other changes

- The help pages render their links, code and emphasis (roxygen markdown
  was not enabled: links to other pages showed as plain text in
  brackets); the links of the online reference to inherited R6 methods
  reach the method.
- Every help page has a running example; help titles follow the two
  families of the article (Normal-Block-Var, Normal-Block-Mean).
- [`summary()`](https://rdrr.io/r/base/summary.html) of a model and
  [`print()`](https://rdrr.io/r/base/print.html) of a sequential fit
  wrap their long lines at the console width; the descriptions of the
  collections are the same for both families.
- The progress line of a collection, rewritten in place, is only printed
  in an interactive session (it made one long line in documents and
  logs). [`print()`](https://rdrr.io/r/base/print.html) of a collection
  no longer suggests
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  for a deviance increase that
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  has already failed to repair.
- Printed outputs speak of clusters of variables rather than blocks.
- Vignettes and README build a known clustering with
  `model.matrix(~ 0 + factor(labels))`.
- The update of the mean-block cluster profiles solves a linear system
  instead of inverting a matrix. Results are unchanged.
- `NB_control(threshold = )` negative runs exactly `niter` iterations,
  without the warning about the iteration cap.
- `fixed_tau` is read from the control list by both families (the public
  `$fixed_tau` field of variance-block models is removed);
  [`update()`](https://rdrr.io/r/stats/update.html) loses the arguments
  `Psi`, `Phi`, `Lambda` and `kappa`, which it stored but never used.
- The packages dplyr, tidyr, tibble and scales are no longer imported,
  and Metrics is no longer suggested. The code shared by the two
  families and by their variants lives in their base classes; results
  are unchanged.

## normalblockr 0.3.0

CRAN release: 2026-09-11

### New model family: clustering in the mean

The package now fits two complementary families. The original
Normal-Block model clusters variables by how they *covary*; the new
mean-block family clusters them by how they *respond* to the covariates,
constraining the mean as `mu_i = C B' X_i` with one regression profile
per cluster.

- `normal_block(..., model = "mean")` fits it, for a known clustering
  (`NormalBlockMeanKnownClusters`) or an unknown one inferred by
  variational EM (`NormalBlockMeanUnknownClusters`), over a range of
  cluster counts (`NormalBlockMeanCollectionClusters`), a penalty path
  (`NormalBlockMeanCollectionSparsity`) or both
  (`NormalBlockMeanCollectionClustersSparsity`).
- Zero-inflated counterparts (`ZINormalBlockMeanKnownClusters`,
  `ZINormalBlockMeanUnknownClusters`), and collections of those over a
  range of cluster counts.
- `noise_covariance` gains a `"full"` shape for this family, whose Sigma
  is the p x p residual covariance rather than a diagonal noise term.
  `"diagonal"` is the default: a full Sigma spends p(p+1)/2 parameters
  that drown the mean structure the criteria are weighing, and selects
  the number of clusters markedly worse as p approaches n. Asking for
  `sparsity > 0` implies `"full"`, since a diagonal precision matrix has
  nothing for the graphical lasso to penalize.
- [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md)
  chains the two families: a mean-block fit, then a variance-block fit
  on its residuals. A heuristic two-stage estimator, not a joint model.
- `NormalBlockData$new()` gains a `zeros` argument, to carry an explicit
  zero-inflation mask when the matrix handed to a model is no longer the
  one carrying the zeros (the residuals of a first stage, say).

### The graphical lasso is now in-package

This also fixes the segfault CRAN reported on
`r-devel-linux-x86_64-fedora-gcc` when re-building
`breast-cancer-proteomics.Rmd`
(`address 0x580, cause 'memory not mapped'`), which our own CI had been
hitting intermittently on Linux.

- `glassoFast` is no longer a dependency. The C++ (V)EM used to call
  back into R once per M-step to reach it – thousands of round trips
  from inside a single `.Call` for one sparsity path, and a recurring
  source of intermittent crashes. The solver now lives in
  `src/graphical_lasso.h`.
- Two bugs in `glassoFast` are fixed on the way. When the empirical
  covariance has no off-diagonal mass the problem separates and the
  solution is diagonal; it returned `1 / max(rho_ii, eps)` there,
  dropping the variance term, so with an unpenalized diagonal it
  returned about 9e15 instead of `1 / S_ii` – and every `q = 1` problem
  takes that branch. Separately, its inner loop could not terminate on
  non-finite input.
- Each M-step warm-starts from the previous one, at a tightened
  threshold: faster *and* closer to the optimum than the previous cold
  starts.

### Bug fixes

- Zero-inflation with more than one zero-inflation covariate (`X0` with
  two or more columns) failed with “non-conformable arguments”: `B0` was
  built transposed. A second bug behind it made `kappa` non-finite when
  the response had no zeros at all. Both were unreachable before, so no
  working fit changes.
- Fixed two crashes on the penalized path, one of them a long-standing
  memory-safety bug (an R object cached in a C++ `static`).

### Other changes

- A collection over cluster counts no longer repeats work that does not
  depend on the cluster count: the OLS fit, the zero-inflation logistic
  regressions, and the shareable part of each clustering heuristic (one
  hierarchical tree cut at each q, one eigendecomposition, one lossless
  row compression) are computed once. Fitted values are unchanged.
- Printed model descriptions now name the residual-covariance shape for
  every family, and the zero-inflated variance-block models name their
  family.

## normalblockr 0.2.1

CRAN release: 2026-09-03

First CRAN submission

- S3 methods [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) for fitted models (any
  `NormalBlockVarBase` subclass), and
  [`print()`](https://rdrr.io/r/base/print.html)/[`summary()`](https://rdrr.io/r/base/summary.html)/[`logLik()`](https://rdrr.io/r/stats/logLik.html)/[`BIC()`](https://rdrr.io/r/stats/AIC.html)
  for collections of models; accessing `$loglik` on a collection now
  raises an informative error instead of silently returning `NULL`.
- Shortened/title-cased man page titles, added missing `@examples`,
  cross-referenced `$plot_network()`/`$latent_network()` in each other’s
  documentation, and replaced a few inefficient matrix operations
  ([`solve()`](https://rdrr.io/r/base/solve.html) on symmetric
  positive-definite matrices, `M %*% t(C)`) with
  `chol2inv(chol())`/[`tcrossprod()`](https://rdrr.io/r/base/crossprod.html).

## normalblockr 0.2.0

### New features

- Zero-inflation extension
  (`ZINormalBlockVarKnownClusters`/`ZINormalBlockVarUnknownClusters`)
  for data with an excess of exact zeros.
- Sparsity path on the cluster-level precision matrix (graphical lasso),
  with warm-starting across penalties
  (`NormalBlockVarCollectionSparsity`, `sparsity = TRUE` in
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)).
- Accelerated variational EM (SQUAREM-style extrapolation) for both
  known- and unknown-clustering models.
- Several clustering-initialization heuristics (`ward2`, `kmeans`,
  `spectral`, `sbm`, selectable via `NB_control(clustering_init = )`),
  and `best_of_inits()` to try several and keep the best-ELBO fit.
- [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  on `NormalBlockVarCollectionClusters`: post-hoc split/merge search
  seeded from neighboring cluster counts, to escape mediocre local
  optima left by independent per-q cold starts.
- New real datasets: `brca_rppa` (breast cancer proteomics), `onema`
  (French stream fish biomass, zero-inflated), `university` (WebKB text
  data), each with a dedicated vignette.

### Other changes

- Renamed the model classes (`NormalBlock*` to `NormalBlockVar*`) for
  consistency; `NormalBlockData` is unchanged.
- `NormalBlockData` rescales columns of `Y` by default; fitted values
  and regression coefficients are reported back on the original scale.
- Removed the `ClustOfVar` dependency (the `kmeansvar` clustering
  heuristic was dropped after benchmarking showed it was both the
  worst-ranked and least reliable of the available heuristics).
- Package cleanup for CRAN submission: license, documentation, and
  package structure.

## normalblockr 0.1.0

- Initial implementation of the Normal-Block model: a Gaussian graphical
  model with a latent clustering structure, for known or unknown
  clusterings, fit by variational EM.
