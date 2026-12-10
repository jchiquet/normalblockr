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
#' * `criteria()`: a data frame with one row per model: number of
#'   parameters, q, number of edges, penalty, log-likelihood, deviance, BIC,
#'   ICL, EBIC and number of iterations (plus the StARS stability along a
#'   sparsity path).
#' @seealso [best_model()] and [pick_model()] to extract a model from a
#' collection, [latent_network()] for the network itself.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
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

#' Number of Observations of a Normal-Block Fit
#'
#' @param object a model or a collection fitted by [normal_block()], a
#' sequential fit ([normal_block_sequential()]) or a cross-validation
#' ([normal_block_cv()]).
#' @param ... not used, only here for S3 compatibility
#' @return the number of observations n (rows of Y).
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
#' nobs(model)
#' @importFrom stats nobs
#' @name nobs.NormalBlockBase
#' @export
nobs.NormalBlockBase <- function(object, ...) object$n
#' @rdname nobs.NormalBlockBase
#' @export
nobs.NormalBlockCollection <- function(object, ...) leaf_models(object)[[1]]$n
#' @rdname nobs.NormalBlockBase
#' @export
nobs.normal_block_sequential <- function(object, ...) nrow(object$residuals)
#' @rdname nobs.NormalBlockBase
#' @export
nobs.normal_block_cv <- function(object, ...) nrow(attr(object, "per_observation"))

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## Model selection in a collection ----

#' Select a Model in a Collection
#'
#' Functions equivalent to the methods of the collections returned by
#' [normal_block()]: `best_model()` selects a model by a criterion,
#' `pick_model()` by its number of clusters or its penalty, `refine()` runs
#' the split and merge search over a collection over q, and
#' `stability_selection()` computes the StARS stability along a sparsity
#' path.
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
#' @param ... further arguments, listed in the sections below:
#' `stability` for `best_model(crit = "StARS")`; `trial_niter`,
#' `max_candidates`, `directions`, `split_rule` and `verbose` for `refine()`;
#' `subsamples` and `n_subsamples` for `stability_selection()`.
#'
#' @section Refining a collection over q:
#' The models of a collection over q are fitted independently, each from its
#' own initial clustering, and can stop at a poor local optimum. `refine()`
#' seeds each model from its neighbours: a cluster of the model with q - 1
#' clusters is split, two clusters of the model with q + 1 are merged. A few
#' candidates are optimized briefly, the best one fully, and it replaces the
#' model only if it lowers the deviance, so `refine()` never degrades a
#' model. Only the values of q whose neighbours are in the collection are
#' refined. [normal_block()] calls it by default (`refine` in
#' [NB_control()]). Its arguments are:
#' - `trial_niter`: the number of iterations of the brief optimization of
#'   each candidate (2 by default);
#' - `max_candidates`: the number of pairs of clusters tried for a merge (30
#'   by default), chosen as the most promising ones; `Inf` tries them all;
#' - `directions`: `"split"`, `"merge"` or both (the default);
#' - `split_rule`: how a cluster is split, `"kmeans"` (the default of the
#'   variance-block family) or `"noise"` (that of the mean-block family);
#' - `verbose`: whether to report, for each q, whether a candidate improved
#'   the model. By default, the `verbose` setting of the collection.
#'
#' @section Stability selection along a sparsity path:
#' The penalized criteria tend to keep many edges. StARS (Liu et al., 2010)
#' refits the path on subsamples of the observations, with the clustering
#' held fixed, and records how often each edge is selected at each penalty.
#' `best_model(x, "StARS", stability = 0.9)` then returns the model with the
#' smallest penalty whose network reaches the required stability, 0.9 by
#' default, or the most stable model when none does. `stability_selection()`
#' runs the subsampling, and `best_model()` calls it when it has not run
#' yet. Its arguments are:
#' - `n_subsamples`: the number of subsamples (10 by default), of size
#'   `10 * sqrt(n)` when n is at least 144, `0.8 * n` otherwise;
#' - `subsamples`: a list of vectors of observation indices, which replaces
#'   the random subsamples.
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
#' data <- NormalBlockData$new(ex$Y, ex$X)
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
#' data <- NormalBlockData$new(ex$Y, ex$X)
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
#' data <- NormalBlockData$new(ex$Y, ex$X)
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
#' @param newdata a [NormalBlockData] object with the same variables and
#' covariates (and zero-inflation covariates) as the training data.
#' @param per_observation whether to return one value per observation
#' rather than their sum.
#' @param ... not used, only here for S3 compatibility
#' @return the held-out log-likelihood, or a vector of `newdata$n` values.
#' @examples
#' ex    <- generate_normal_block_var_data(n = 80, p = 20, d = 1, q = 3)
#' train <- NormalBlockData$new(ex$Y[1:60, ], ex$X[1:60, , drop = FALSE])
#' test  <- NormalBlockData$new(ex$Y[61:80, ], ex$X[61:80, , drop = FALSE])
#' model <- normal_block(train, blocks = 3, control = NB_control(verbose = FALSE))
#' heldout_loglik(model, test)
#' @export
heldout_loglik <- function(x, newdata, per_observation = FALSE, ...) UseMethod("heldout_loglik")
#' @export
heldout_loglik.default <- function(x, newdata, per_observation = FALSE, ...)
  stop_no_method("heldout_loglik", x, "a model fitted by normal_block()")
#' @export
heldout_loglik.NormalBlockBase <- function(x, newdata, per_observation = FALSE, ...) {
  check_data(newdata, "newdata")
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
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
#' coef(stage(fit, "mean"))
#' @export
stage <- function(x, which = c("mean", "var")) {
  if (!inherits(x, "normal_block_sequential"))
    stop_no_method("stage", x, "a sequential fit (normal_block_sequential())")
  x[[match.arg(which)]]
}
