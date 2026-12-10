## =========================================================================================
##
## PUBLIC S3 METHODS FOR NormalBlockCollection
##
## =========================================================================================

isNBcollection <- function(object) inherits(object, "NormalBlockCollection")

#' Methods for a Collection of Normal-Block Models
#'
#' The usual methods of \pkg{stats} and base R for a collection of models
#' fitted by [normal_block()] (see [normal_block_collections]).
#'
#' @details
#' - `logLik()` and `BIC()` return the (variational) log-likelihood and BIC
#'   of every model of the collection, see [model_methods] for a single model.
#' - `print()` gives the model type and the range of q or of penalties
#'   explored; `summary()` adds the table of criteria.
#' - `plot()` draws the selection criteria against q for a collection over q,
#'   against the penalty for a path of penalties, with a dashed line at the
#'   model selected by each criterion; as a heatmap over q and the penalty for
#'   a collection over both.
#'
#' @param object,x a collection of models fitted by [normal_block()]; for
#' `print.summary.NormalBlockCollection()`, the output of `summary()`.
#' @param ... for `plot()`, `criteria` (the criteria to plot, among
#' `"deviance"`, `"ICL"`, `"BIC"` and `"EBIC"`) for a collection over q or a
#' path of penalties, plus `log.x` for the latter; `criterion` (a single one)
#' and `n_intervals` for a collection over both. Not used by the other methods.
#' @return
#' - `logLik()`, `BIC()`: a vector with one value per model of the collection.
#' - `summary()`: an object of class `summary.NormalBlockCollection`, a list
#'   with the collection's `who_am_I`, `criteria`, `q_range` and
#'   `sparsity_range`.
#' - `print()`: `x`, invisibly.
#' - `plot()`: the [ggplot2::ggplot] object, invisibly; called for its side
#'   effect of plotting.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
#' fits
#' summary(fits)
#' logLik(fits)
#' BIC(fits)
#' plot(fits)
#' plot(fits, criteria = c("BIC", "ICL"))
#' @name collection_methods
NULL

#' @rdname collection_methods
#' @importFrom stats logLik
#' @export
logLik.NormalBlockCollection <- function(object, ...) {
  stopifnot(isNBcollection(object))
  object$criteria$loglik
}

#' @rdname collection_methods
#' @importFrom stats BIC
#' @export
BIC.NormalBlockCollection <- function(object, ...) {
  stopifnot(isNBcollection(object))
  object$criteria$BIC
}

#' @rdname collection_methods
#' @export
plot.NormalBlockCollection <- function(x, ...) {
  stopifnot(isNBcollection(x))
  p <- x$plot(...)
  print(p)
  invisible(p)
}

#' @rdname collection_methods
#' @export
print.NormalBlockCollection <- function(x, ...) {
  stopifnot(isNBcollection(x))
  x$print()
  invisible(x)
}

#' @rdname collection_methods
#' @export
summary.NormalBlockCollection <- function(object, ...) {
  stopifnot(isNBcollection(object))
  object$summary()
}

#' @rdname collection_methods
#' @export
print.summary.NormalBlockCollection <- function(x, ...) {
  cat("A", x$who_am_I, "\n")
  cat("===========================================================================\n")
  if (length(x$q_range) > 1)
    cat("    q ranging from", x$q_range[1], "to", x$q_range[2], "\n")
  if (length(x$sparsity_range) > 1)
    cat("    sparsity ranging from", signif(x$sparsity_range[1], 3),
        "to", signif(x$sparsity_range[2], 3), "\n")
  cat("===========================================================================\n")
  print(as.data.frame(round(x$criteria, digits = 3), row.names = rep("", nrow(x$criteria))))
  invisible(x)
}
