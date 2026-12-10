## ===================================================================================
##
## PUBLIC S3 METHODS FOR NormalBlockBase (all families)
##
## ===================================================================================

#' Methods for a Normal-Block Model
#'
#' The usual methods of \pkg{stats} and base R for a model fitted by
#' [normal_block()], of either family (see [normal_block_models]).
#'
#' @details
#' - `coef()` extracts the regression coefficients B. For the variance-block
#'   models, one column per variable, on the original scale of Y even when the
#'   variables were rescaled for the fit. For the mean-block models, one column
#'   per cluster, on the scale of the fit (the original one by default), since
#'   a profile is shared by variables of different scales.
#' - `sigma()` extracts the covariance matrix `Omega^-1`. For the
#'   variance-block models, the q x q covariance of the latent block signals,
#'   on the scale of the fit (it has no original-scale counterpart when the
#'   variables of a block were rescaled by different factors). For the
#'   mean-block models, the p x p residual covariance between variables, on the
#'   original scale of Y.
#' - `fitted()` extracts the fitted values, on the original scale of Y. For
#'   the variance-block models, they include the posterior mean of the latent
#'   block signals, `X B + E[W] C'`; for the mean-block models, they are
#'   `X B C'` (with the posterior cluster probabilities when the clustering is
#'   unknown). Zero-inflated models set the observed zeros to 0.
#'   `residuals()` returns `Y - fitted(object)`.
#' - `predict()` predicts the mean of Y for new covariates, on the original
#'   scale of Y: `B' X` for the variance-block models (the latent block
#'   signals, centered, average out, unlike in `fitted()`), `C B' X` for the
#'   mean-block models. For zero-inflated models, the mean of the Gaussian
#'   component.
#' - `logLik()` returns the (variational) log-likelihood, compatible with
#'   [stats::AIC()]. It is computed on the scale of the data the model was
#'   fitted on (rescaled or not, see [NormalBlockData]); [heldout_loglik()]
#'   gives a log-likelihood on the original scale of Y.
#' - `BIC()` returns the (variational) BIC, `deviance + penalty` (lower is
#'   better). The penalty charges each group of parameters the log of the
#'   number of observations informing it, so it differs from the default of
#'   [stats::BIC()], `log(nobs) * df`, computed from `logLik()`.
#' - `print()` gives the model type, its criteria and the functions to explore
#'   it; `summary()` adds the cluster sizes and the density of the network.
#' - `plot()` draws the objective (log-likelihood or ELBO) along the
#'   iterations of the algorithm.
#'
#' @param object,x a model fitted by [normal_block()]; for
#' `print.summary.NormalBlockBase()`, the output of `summary()`.
#' @param new_X a matrix of covariates for new observations, with the columns
#' of the design matrix X.
#' @param ... not used, only here for S3 compatibility
#' @return
#' - `coef()`: a d x p (variance-block) or d x q (mean-block) matrix.
#' - `sigma()`: a q x q (variance-block) or p x p (mean-block) matrix.
#' - `fitted()`, `residuals()`: an n x p matrix.
#' - `predict()`: a matrix with one row per row of `new_X` and p columns.
#' - `logLik()`: an object of class `"logLik"`, with attributes `df` and
#'   `nobs`, the numbers of parameters and of observations.
#' - `BIC()`: a number.
#' - `summary()`: an object of class `summary.NormalBlockBase`, a list with
#'   the model's `who_am_I`, `criteria`, `cluster_sizes`, `n_edges` and
#'   network `density`.
#' - `print()`: `x`, invisibly.
#' - `plot()`: the [ggplot2::ggplot] object, invisibly; called for its side
#'   effect of plotting.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
#' model
#' summary(model)
#' coef(model)[, 1:5]
#' sigma(model)
#' head(fitted(model)[, 1:5])
#' head(residuals(model)[, 1:5])
#' predict(model, ex$X[1:3, , drop = FALSE])[, 1:5]
#' logLik(model)
#' BIC(model)
#' plot(model)
#' @name model_methods
NULL

#' @rdname model_methods
#' @export
coef.NormalBlockBase <- function(object, ...){
  stopifnot(isNB(object))
  B <- object$model_par$B
  if (inherits(object, "NormalBlockVarBase")) {
    B <- B * matrix(object$data$Y_scale, nrow(B), ncol(B), byrow = TRUE)
    cols <- colnames(object$data$Y)
  } else {
    cols <- cluster_names(ncol(B))
  }
  with_dimnames(B, colnames(object$data$X), cols)
}

#' @rdname model_methods
#' @importFrom stats sigma
#' @export
sigma.NormalBlockBase <- function(object, ...){
  stopifnot(isNB(object))
  S <- chol2inv(chol(object$model_par$Omega))
  if (inherits(object, "NormalBlockMeanBase")) S <- S * tcrossprod(object$data$Y_scale)
  with_dimnames(S, network_nodes_names(object), network_nodes_names(object))
}

#' @rdname model_methods
#' @export
fitted.NormalBlockBase <- function(object, ...){
  stopifnot(isNB(object))
  with_dimnames(object$fitted, rownames(object$data$Y), colnames(object$data$Y))
}

#' @rdname model_methods
#' @importFrom stats residuals
#' @export
residuals.NormalBlockBase <- function(object, ...){
  stopifnot(isNB(object))
  with_dimnames(object$data$Y_original - object$fitted,
                rownames(object$data$Y), colnames(object$data$Y))
}

#' @rdname model_methods
#' @export
predict.NormalBlockBase <- function(object, new_X, ...){
  stopifnot(isNB(object))
  with_dimnames(object$predict(new_X), rownames(new_X), colnames(object$data$Y))
}

#' @rdname model_methods
#' @importFrom stats logLik
#' @export
logLik.NormalBlockBase <- function(object, ...) {
  stopifnot(isNB(object))
  structure(object$loglik, class = "logLik", df = object$nb_param, nobs = object$n)
}

#' @rdname model_methods
#' @importFrom stats BIC
#' @export
BIC.NormalBlockBase <- function(object, ...) {
  stopifnot(isNB(object))
  object$BIC
}

#' @rdname model_methods
#' @export
print.NormalBlockBase <- function(x, ...) {
  stopifnot(isNB(x))
  x$print()
  invisible(x)
}

#' @rdname model_methods
#' @export
summary.NormalBlockBase <- function(object, ...) {
  stopifnot(isNB(object))
  ## the network lives on Omega: q x q (variance-block) or p x p (mean-block)
  size <- ncol(object$model_par$Omega)
  res <- list(
    who_am_I      = object$who_am_I,
    criteria      = object$criteria,
    cluster_sizes = object$cluster_sizes,
    n_edges       = object$n_edges,
    density       = if (size > 1) object$n_edges / choose(size, 2) else NA
  )
  class(res) <- "summary.NormalBlockBase"
  res
}

#' @rdname model_methods
#' @export
print.summary.NormalBlockBase <- function(x, ...) {
  cat(paste0("A ", x$who_am_I, ".\n"))
  cat("===========================================================================\n")
  print(as.data.frame(round(x$criteria, digits = 3), row.names = ""))
  cat("===========================================================================\n")
  cat_wrapped(paste(x$cluster_sizes, collapse = ", "), label = "* Cluster sizes: ")
  cat("* Network: ", x$n_edges, " edge(s), density = ",
      if (is.na(x$density)) NA else round(x$density, 3), "\n", sep = "")
  invisible(x)
}

#' @rdname model_methods
#' @export
plot.NormalBlockBase <- function(x, ...) {
  stopifnot(isNB(x))
  p <- x$plot()
  print(p)
  invisible(p)
}

## names of the clusters, as in the network plots
cluster_names <- function(q) paste0("Cluster_", seq_len(q))

## names of the nodes of a model's network: the clusters (variance-block) or
## the variables (mean-block)
network_nodes_names <- function(model) {
  if (inherits(model, "NormalBlockVarBase")) cluster_names(model$q) else colnames(model$data$Y)
}

## names the dimensions of a matrix when they match its size
with_dimnames <- function(M, rows = NULL, cols = NULL) {
  M <- as.matrix(M)
  if (length(rows) == nrow(M)) rownames(M) <- rows
  if (length(cols) == ncol(M)) colnames(M) <- cols
  M
}
