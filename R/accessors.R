## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  ACCESSORS AND FUNCTIONS EQUIVALENT TO R6 METHODS ###
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## Generic functions over the objects returned by normal_block(),
## normal_block_sequential() and normal_block_cv(). They return the
## corresponding R6 field, or call the corresponding R6 method: the `$`
## interface remains available, these functions are the recommended one.

# error of the default methods: which objects a function applies to
stop_no_method <- function(fun, x, applies_to) {
  stop("`", fun, "()` applies to ", applies_to, ", not to an object of class ",
       class(x)[1], ".", call. = FALSE)
}

ANY_FIT <- "a model or a collection fitted by normal_block()"

# the models of a collection, in the order of its criteria table
leaf_models <- function(x) {
  unlist(lapply(x$models, function(m) if (isNBcollection(m)) leaf_models(m) else list(m)),
         recursive = FALSE)
}

# labels of the models of a collection, from what varies across them
model_labels <- function(x) {
  crit <- x$criteria
  parts <- list(if (length(unique(crit$q)) > 1) paste0("q=", crit$q),
                if (length(unique(crit$sparsity)) > 1) paste0("sparsity=", signif(crit$sparsity, 3)))
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) return(NULL)
  do.call(paste, c(parts, sep = ", "))
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## Accessors ----

#' Accessors to Normal-Block Models and Collections
#'
#' Extract the main quantities of a fitted model, of a collection of models,
#' of a sequential fit ([normal_block_sequential()]) or of a cross-validation
#' ([normal_block_cv()]), without reaching into the fields of the objects.
#'
#' @param x a model or a collection fitted by [normal_block()]; for
#' `n_clusters()`, `clustering()` and `cluster_sizes()`, also a sequential
#' fit, and for `n_clusters()` a cross-validation.
#' @param ... not used, only here for S3 compatibility
#' @return
#' * `n_clusters()`: the number of clusters q of a model; for a collection,
#'   the q of each of its models; for a sequential fit, the q of each stage
#'   (`mean`, `var`); for a cross-validation, the q selected by the
#'   one-standard-error rule.
#' * `clustering()`: the cluster of each variable, named after the columns of
#'   Y (the most probable one when the clustering is estimated); for a
#'   collection, a list with the clustering of each model; for a sequential
#'   fit, a list with that of each stage.
#' * `memberships()`: the p x q matrix of cluster memberships, indicators for
#'   a known clustering, posterior probabilities otherwise.
#' * `cluster_sizes()`: the number of variables in each cluster; for a
#'   sequential fit, a list with those of each stage.
#' * `n_edges()`: the number of edges of the network, between clusters
#'   (variance-block) or between variables (mean-block); for a collection,
#'   that of each model.
#' * `criteria()`: a data frame with one row per model: log-likelihood,
#'   deviance, BIC, ICL, EBIC, number of parameters, q, number of edges...
#' @seealso [best_model()] and [pick_model()] to extract a model from a
#' collection, [latent_network()] for the network itself.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:4, control = NB_control(verbose = FALSE))
#' n_clusters(fits)
#' criteria(fits)
#' model <- best_model(fits, "ICL")
#' n_clusters(model)
#' clustering(model)
#' cluster_sizes(model)
#' n_edges(model)
#' head(memberships(model))
#' @name accessors
NULL

#' @rdname accessors
#' @export
n_clusters <- function(x, ...) UseMethod("n_clusters")
#' @export
n_clusters.default <- function(x, ...)
  stop_no_method("n_clusters", x, "a fitted model, a collection, a sequential fit or a cross-validation")
#' @export
n_clusters.NormalBlockBase <- function(x, ...) x$q
#' @export
n_clusters.NormalBlockCollection <- function(x, ...) x$criteria$q
#' @export
n_clusters.normal_block_sequential <- function(x, ...) c(mean = x$mean$q, var = x$var$q)
#' @export
n_clusters.normal_block_cv <- function(x, ...) attr(x, "best")

#' @rdname accessors
#' @export
clustering <- function(x, ...) UseMethod("clustering")
#' @export
clustering.default <- function(x, ...)
  stop_no_method("clustering", x, "a fitted model, a collection or a sequential fit")
#' @export
clustering.NormalBlockBase <- function(x, ...) x$clustering
#' @export
clustering.NormalBlockCollection <- function(x, ...)
  stats::setNames(lapply(leaf_models(x), function(m) m$clustering), model_labels(x))
#' @export
clustering.normal_block_sequential <- function(x, ...)
  list(mean = x$mean$clustering, var = x$var$clustering)

#' @rdname accessors
#' @export
memberships <- function(x, ...) UseMethod("memberships")
#' @export
memberships.default <- function(x, ...) stop_no_method("memberships", x, "a fitted model")
#' @export
memberships.NormalBlockBase <- function(x, ...)
  with_dimnames(x$memberships, colnames(x$data$Y), cluster_names(x$q))

#' @rdname accessors
#' @export
cluster_sizes <- function(x, ...) UseMethod("cluster_sizes")
#' @export
cluster_sizes.default <- function(x, ...)
  stop_no_method("cluster_sizes", x, "a fitted model or a sequential fit")
#' @export
cluster_sizes.NormalBlockBase <- function(x, ...) x$cluster_sizes
#' @export
cluster_sizes.normal_block_sequential <- function(x, ...)
  list(mean = x$mean$cluster_sizes, var = x$var$cluster_sizes)

#' @rdname accessors
#' @export
n_edges <- function(x, ...) UseMethod("n_edges")
#' @export
n_edges.default <- function(x, ...) stop_no_method("n_edges", x, ANY_FIT)
#' @export
n_edges.NormalBlockBase <- function(x, ...) x$n_edges
#' @export
n_edges.NormalBlockCollection <- function(x, ...) x$criteria$n_edges

#' @rdname accessors
#' @export
criteria <- function(x, ...) UseMethod("criteria")
#' @export
criteria.default <- function(x, ...) stop_no_method("criteria", x, ANY_FIT)
#' @export
criteria.NormalBlockBase <- function(x, ...) x$criteria
#' @export
criteria.NormalBlockCollection <- function(x, ...) {
  crit <- x$criteria
  rownames(crit) <- NULL
  crit
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## The layer of zeros ----

#' Probabilities of Zero of a Zero-Inflated Model
#'
#' The probabilities \eqn{\kappa_{ij}} that the entries of Y are zeros, in a
#' zero-inflated model. They are estimated before the (V)EM algorithm, by one
#' logistic regression per variable on the zero-inflation design `X0` of
#' [normal_block_data()], and do not depend on the latent variables: the
#' Gaussian part of the model is fitted on the non-zero entries, as if the
#' zeros were missing. With an intercept only (the default `X0`), the
#' probability of zero of a variable is its proportion of zeros. The
#' coefficients of the regressions are given by `coef(x, type = "zero")`.
#'
#' @param x a zero-inflated model, or a collection of zero-inflated models,
#' fitted by [normal_block()].
#' @param X0 an optional zero-inflation design matrix with the columns of the
#' one used to fit the model, for the probabilities at new observations.
#' @param ... not used, only here for S3 compatibility
#' @return an n x p matrix of probabilities, named after the rows and the
#' columns of Y (the rows of `X0` when given). The models of a collection
#' share it, being fitted on the same data.
#' @seealso [coef()][model_methods] with `type = "zero"`, and
#' `vignette("zero-inflated-normal-block")`.
#' @examples
#' ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' Y <- ex$Y
#' Y[sample(length(Y), 200)] <- 0
#' model <- normal_block(Y, blocks = 3, zero_inflation = TRUE,
#'                       control = NB_control(verbose = FALSE))
#' zero_probabilities(model)[1:3, 1:5]
#' coef(model, type = "zero")[, 1:5]
#' @export
zero_probabilities <- function(x, ...) UseMethod("zero_probabilities")
#' @export
zero_probabilities.default <- function(x, ...)
  stop_no_method("zero_probabilities", x, "a zero-inflated model or collection fitted by normal_block()")
#' @rdname zero_probabilities
#' @export
zero_probabilities.NormalBlockBase <- function(x, X0 = NULL, ...) {
  check_zero_inflated(x, "zero_probabilities")
  kappa <- x$model_par$kappa
  rows <- rownames(x$data$Y)
  if (!is.null(X0)) {
    X0 <- check_numeric_matrix(X0, "X0")
    B0 <- x$model_par$B0
    if (ncol(X0) != nrow(B0))
      stop("`X0` must have the ", nrow(B0), " column(s) of the zero-inflation design ",
           "the model was fitted with.", call. = FALSE)
    ## without any zero in the data, the probabilities are 0 by construction
    kappa <- if (all(kappa == 0)) matrix(0, nrow(X0), x$p) else stats::plogis(X0 %*% B0)
    rows <- rownames(X0)
  }
  with_dimnames(kappa, rows, colnames(x$data$Y))
}
#' @rdname zero_probabilities
#' @export
zero_probabilities.NormalBlockCollection <- function(x, X0 = NULL, ...)
  zero_probabilities(leaf_models(x)[[1]], X0 = X0)

# error for a model that is not zero-inflated
check_zero_inflated <- function(x, fun) {
  if (!isTRUE(x$zero_inflation))
    stop("`", fun, "()` applies to zero-inflated models (`zero_inflation = TRUE`).", call. = FALSE)
}

## nobs() methods, documented with the other methods of each class
#' @importFrom stats nobs
#' @rdname model_methods
#' @export
nobs.NormalBlockBase <- function(object, ...) object$n
#' @rdname collection_methods
#' @export
nobs.NormalBlockCollection <- function(object, ...) leaf_models(object)[[1]]$n
#' @rdname sequential_methods
#' @export
nobs.normal_block_sequential <- function(object, ...) nrow(object$residuals)
#' @rdname cv_methods
#' @export
nobs.normal_block_cv <- function(object, ...) nrow(attr(object, "per_observation"))

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## Model selection in a collection ----

#' Select a Model in a Collection
#'
#' `best_model()` selects a model of a collection by a criterion,
#' `pick_model()` by its number of clusters or its penalty. `refine()` and
#' `stability_selection()` improve a collection over q and a sparsity path.
#'
#' @param x a collection of models, fitted by [normal_block()].
#' @param crit the selection criterion: "ICL" (the default for a collection
#' over q, or over q and the penalty), "BIC" (the default along a sparsity
#' path), "EBIC", "deviance" (collection over q only) or "StARS" (sparsity
#' path only, see `stability_selection()`).
#' @param q the number of clusters of the model, for a collection over q, or
#' over q and the penalty.
#' @param sparsity the penalty of the model, for a collection along a
#' sparsity path, or over q and the penalty; the closest penalty of the
#' path when it is not on it. With a collection over q and the penalty,
#' leaving it out gives the whole sparsity path at that q.
#' @param ... further arguments, passed to the R6 method:
#' - `best_model()`: `stability`, the stability required by StARS (0.9 by
#'   default);
#' - `refine()`: `trial_niter`, the number of iterations of the brief
#'   optimization of each candidate; `max_candidates`, the number of pairs of
#'   clusters tried for a merge; `directions`, `"split"`, `"merge"` or both;
#'   `split_rule`, `"kmeans"` or `"noise"`; `verbose`;
#' - `stability_selection()`: `n_subsamples`, the number of subsamples (10 by
#'   default), or `subsamples`, a list of vectors of observation indices.
#' @details
#' `refine()` seeds each model of a collection over q from its neighbours, by
#' splitting a cluster of the model with q - 1 clusters and merging two
#' clusters of the model with q + 1. A candidate replaces the model only if it
#' lowers the deviance. [normal_block()] calls it by default.
#'
#' `stability_selection()` refits a sparsity path on subsamples of the
#' observations, with the clustering held fixed (StARS, Liu et al., 2010).
#' The subsamples keep every category of a categorical design, and every
#' variable varies in them.
#' `best_model(x, "StARS")` then returns the model with the smallest penalty
#' whose network is stable enough, and runs `stability_selection()` first if
#' needed.
#' @references Liu, H., Roeder, K. and Wasserman, L. (2010). Stability
#' approach to regularization selection (StARS) for high dimensional
#' graphical models. *Advances in Neural Information Processing Systems*, 23.
#' @return
#' * `best_model()`, `pick_model()`: a fitted model (or, for `pick_model()`
#'   without `sparsity` on a collection over q and the penalty, a sparsity
#'   path). `best_model()` returns a copy, `pick_model()` the model of the
#'   collection itself.
#' * `refine()`, `stability_selection()`: the collection, invisibly. Both
#'   modify the collection in place (R6 objects are references), so that
#'   `refine(fits)` and `fits <- refine(fits)` are equivalent.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:4,
#'                      control = NB_control(verbose = FALSE, refine = FALSE))
#' refine(fits)
#' n_clusters(best_model(fits, "BIC"))
#' n_clusters(pick_model(fits, q = 2))
#' ## a sparsity path
#' path <- normal_block(data, blocks = 3, sparsity = TRUE,
#'                      control = NB_control(verbose = FALSE, n_sparsity_penalties = 5))
#' stability_selection(path, n_subsamples = 5)
#' n_edges(best_model(path, "StARS"))
#' @name model_selection
NULL

#' @rdname model_selection
#' @export
best_model <- function(x, crit, ...) UseMethod("best_model")
#' @export
best_model.default <- function(x, crit, ...)
  stop_no_method("best_model", x, "a collection of models fitted by normal_block()")
#' @export
best_model.NormalBlockCollection <- function(x, crit, ...)
  if (missing(crit)) x$get_best_model(...) else x$get_best_model(crit, ...)

#' @rdname model_selection
#' @export
pick_model <- function(x, q = NULL, sparsity = NULL) UseMethod("pick_model")
#' @export
pick_model.default <- function(x, q = NULL, sparsity = NULL)
  stop_no_method("pick_model", x, "a collection of models fitted by normal_block()")
#' @export
pick_model.NormalBlockCollectionClusters <- function(x, q = NULL, sparsity = NULL) {
  if (is.null(q)) stop("`q` is needed to pick a model in a collection over q.", call. = FALSE)
  if (!is.null(sparsity)) warning("`sparsity` is ignored: the collection is over q only.", call. = FALSE)
  check_count(q, "q")
  x$get_model(q)
}
#' @export
pick_model.NormalBlockCollectionSparsity <- function(x, q = NULL, sparsity = NULL) {
  if (is.null(sparsity)) stop("`sparsity` is needed to pick a model along a sparsity path.", call. = FALSE)
  if (!is.null(q)) warning("`q` is ignored: the models of a sparsity path share the same q.", call. = FALSE)
  check_number(sparsity, "sparsity", lower = 0)
  x$get_model(sparsity)
}
#' @export
pick_model.NormalBlockCollectionClustersSparsity <- function(x, q = NULL, sparsity = NULL) {
  if (is.null(q)) stop("`q` is needed to pick a model in a collection over q and the penalty.",
                       call. = FALSE)
  check_count(q, "q")
  if (is.null(sparsity)) return(x$get_model(q))
  check_number(sparsity, "sparsity", lower = 0)
  x$get_model(q, sparsity)
}

#' @rdname model_selection
#' @export
refine <- function(x, ...) UseMethod("refine")
#' @export
refine.default <- function(x, ...)
  stop_no_method("refine", x, "a collection over a range of numbers of clusters")
#' @export
refine.NormalBlockCollectionClusters <- function(x, ...) {
  x$refine(...)
  invisible(x)
}

#' @rdname model_selection
#' @export
stability_selection <- function(x, ...) UseMethod("stability_selection")
#' @export
stability_selection.default <- function(x, ...)
  stop_no_method("stability_selection", x, "a collection along a sparsity path (sparsity = TRUE)")
#' @export
stability_selection.NormalBlockCollectionSparsity <- function(x, ...) {
  x$stability_selection(...)
  invisible(x)
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## Network and diagnostics of a model ----

#' Network of a Normal-Block Model
#'
#' `latent_network()` extracts the network encoded by the precision matrix
#' Omega, between clusters for the variance-block family, between variables
#' for the mean-block family; `plot_network()` draws it.
#'
#' @param x a model fitted by [normal_block()].
#' @param type the value of the edges: "partial_cor" (partial correlations,
#' the default), "support" (binary edges) or, for `latent_network()`,
#' "precision" (entries of Omega, on the scale of the fit).
#' @param ... for `latent_network()`, not used; for `plot_network()`, passed to the `plot_network()` method of
#' the model: `output` ("igraph" or "corrplot"), `edge.color`,
#' `remove.isolated`, `node.labels`, `layout` and `plot`.
#' @return `latent_network()`: a sparse square matrix, q x q
#' (variance-block) or p x p (mean-block), with named rows and columns.
#' `plot_network()`: the igraph object or the matrix drawn, invisibly.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, sparsity = 0.1,
#'                       control = NB_control(verbose = FALSE))
#' latent_network(model, "support")
#' plot_network(model)
#' @name latent_network
NULL

#' @rdname latent_network
#' @export
latent_network <- function(x, type = c("partial_cor", "support", "precision"), ...)
  UseMethod("latent_network")
#' @export
latent_network.default <- function(x, type = c("partial_cor", "support", "precision"), ...)
  stop_no_method("latent_network", x, "a model fitted by normal_block()")
#' @export
latent_network.NormalBlockBase <- function(x, type = c("partial_cor", "support", "precision"), ...)
  x$latent_network(match.arg(type))

#' @rdname latent_network
#' @export
plot_network <- function(x, type = c("partial_cor", "support"), ...) UseMethod("plot_network")
#' @export
plot_network.default <- function(x, type = c("partial_cor", "support"), ...)
  stop_no_method("plot_network", x, "a model fitted by normal_block()")
#' @export
plot_network.NormalBlockBase <- function(x, type = c("partial_cor", "support"), ...)
  x$plot_network(match.arg(type), ...)

#' Within-Block Correlations of a Variance-Block Model
#'
#' Checks that the blocks gather positively co-varying variables, as the
#' variance-block model requires: compares, for each block, the empirical
#' correlations of the residuals `Y - XB` with those implied by the model.
#' @param x a variance-block model fitted by [normal_block()].
#' @param ... not used, only here for S3 compatibility
#' @return a data frame with one row per block: `block`, `size`, the mean
#' and minimum of the empirical within-block correlations (`mean_cor`,
#' `min_cor`), the proportion of negative ones (`prop_negative`), and the
#' mean correlation implied by the model (`model_cor`). `NA` for blocks
#' with fewer than two variables.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
#' within_block_correlations(model)
#' @export
within_block_correlations <- function(x, ...) UseMethod("within_block_correlations")
#' @export
within_block_correlations.default <- function(x, ...)
  stop_no_method("within_block_correlations", x, "a variance-block model fitted by normal_block()")
#' @export
within_block_correlations.NormalBlockVarBase <- function(x, ...) x$within_block_correlations()

#' Held-Out Log-Likelihood of a Normal-Block Model
#'
#' The log-likelihood of new observations at the fitted parameters and, for
#' an estimated clustering, at the most probable partition. It is exact, and
#' given on Y's original scale. [normal_block_cv()] uses it to select the
#' number of clusters by cross-validation.
#' @param x a model fitted by [normal_block()].
#' @param newdata the new responses, a numeric matrix with the same
#' variables as the training data and their covariates in `X`; or a
#' [NormalBlockData] object holding both (and zero-inflation covariates).
#' @param X the covariates of the new observations, when `newdata` is a
#' matrix; `NULL` for an intercept only.
#' @param per_observation whether to return one value per observation
#' rather than their sum.
#' @param ... not used, only here for S3 compatibility
#' @return the held-out log-likelihood, or a vector of `newdata$n` values.
#' @examples
#' ex    <- generate_normal_block_var_data(n = 80, p = 20, d = 1, q = 3)
#' train <- normal_block_data(ex$Y[1:60, ], ex$X[1:60, , drop = FALSE])
#' test  <- normal_block_data(ex$Y[61:80, ], ex$X[61:80, , drop = FALSE])
#' model <- normal_block(train, blocks = 3, control = NB_control(verbose = FALSE))
#' heldout_loglik(model, test)
#' @export
heldout_loglik <- function(x, newdata, per_observation = FALSE, X = NULL, ...) UseMethod("heldout_loglik")
#' @export
heldout_loglik.default <- function(x, newdata, per_observation = FALSE, X = NULL, ...)
  stop_no_method("heldout_loglik", x, "a model fitted by normal_block()")
#' @export
heldout_loglik.NormalBlockBase <- function(x, newdata, per_observation = FALSE, X = NULL, ...) {
  newdata <- as_normal_block_data(newdata, X, "newdata")
  check_flag(per_observation)
  x$heldout_loglik(newdata, per_observation)
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## The two stages of a sequential fit ----

#' One Stage of a Sequential Fit
#'
#' Extracts the model fitted at one stage of [normal_block_sequential()].
#' @param x a sequential fit, from [normal_block_sequential()].
#' @param which the stage: "mean" (the mean-block model, fitted first) or
#' "var" (the variance-block model, fitted on its residuals).
#' @return the fitted model of that stage.
#' @examples
#' ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
#' coef(stage(fit, "mean"))
#' @export
stage <- function(x, which = c("mean", "var")) {
  if (!inherits(x, "normal_block_sequential"))
    stop_no_method("stage", x, "a sequential fit (normal_block_sequential())")
  x[[match.arg(which)]]
}
