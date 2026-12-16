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
#' - `coef()`: the regression coefficients B, one column per variable for the
#'   variance-block models (on the original scale of Y), one column per
#'   cluster for the mean-block models. With `type = "zero"`, for a
#'   zero-inflated model, the coefficients of the logistic regressions of the
#'   zeros on the zero-inflation design X0, one column per variable (see
#'   [zero_probabilities()]).
#' - `sigma()`: the covariance `Omega^-1`, between the latent block signals
#'   for the variance-block models (on the scale of the fit), between the
#'   variables for the mean-block models.
#' - `fitted()`: the fitted values on the original scale of Y, `X B + E[W] C'`
#'   for the variance-block models, `X B C'` for the mean-block models; the
#'   observed zeros of zero-inflated models are set to 0. `residuals()`
#'   returns `Y - fitted(object)`.
#' - `predict()`: the mean of Y for new covariates, without the latent block
#'   signals of the variance-block models.
#' - `logLik()`: the (variational) log-likelihood, on the scale of the fit;
#'   [heldout_loglik()] gives it on the original scale of Y.
#' - `BIC()`: the (variational) BIC, whose penalty charges each group of
#'   parameters the log of the number of observations informing it, unlike
#'   [stats::BIC()] computed from `logLik()`.
#' - `nobs()`: the number of observations n, the rows of Y.
#' - `print()`, `summary()`: the model, its criteria, the cluster sizes and
#'   the density of the network.
#' - `plot()`: the objective along the iterations of the algorithm.
#'
#' @param object,x a model fitted by [normal_block()]; for
#' `print.summary.NormalBlockBase()`, the output of `summary()`.
#' @param new_X a matrix of covariates for new observations, with the columns
#' of the design matrix X.
#' @param type for `coef()`, `"mean"` (the default) for the regression
#' coefficients B, or `"zero"` for those of the probabilities of zero of a
#' zero-inflated model.
#' @param ... not used, only here for S3 compatibility
#' @return
#' - `coef()`: a d x p (variance-block) or d x q (mean-block) matrix; with
#'   `type = "zero"`, a d0 x p matrix.
#' - `sigma()`: a q x q (variance-block) or p x p (mean-block) matrix.
#' - `fitted()`, `residuals()`, `predict()`: a matrix with p columns.
#' - `logLik()`: an object of class `"logLik"`.
#' - `BIC()`, `nobs()`: a number.
#' - `summary()`: an object of class `summary.NormalBlockBase`.
#' - `print()`, `plot()`: `x` or the [ggplot2::ggplot] object, invisibly.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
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
#' nobs(model)
#' plot(model)
#' @name model_methods
NULL

#' @rdname model_methods
#' @export
coef.NormalBlockBase <- function(object, type = c("mean", "zero"), ...){
  stopifnot(isNB(object))
  type <- match.arg(type)
  if (type == "zero") {
    check_zero_inflated(object, "coef")
    return(with_dimnames(object$model_par$B0, colnames(object$data$X0), colnames(object$data$Y)))
  }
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
  cat_criteria_table(x$criteria)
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
