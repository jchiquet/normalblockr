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
#' - `logLik()`, `BIC()`: the values of every model of the collection.
#' - `nobs()`: the number of observations n, shared by its models.
#' - `print()`, `summary()`: the values explored and the table of criteria.
#' - `plot()`: the criteria against q or the penalty, with a dashed line at
#'   the model selected by each; a heatmap for a collection over both.
#'
#' @param object,x a collection of models fitted by [normal_block()]; for
#' `print.summary.NormalBlockCollection()`, the output of `summary()`.
#' @param ... for `plot()`, `criteria` (the criteria to plot, among
#' `"deviance"`, `"ICL"`, `"BIC"` and `"EBIC"`) for a collection over q or a
#' path of penalties, plus `log.x` for the latter; `criterion` (a single one)
#' and `n_intervals` for a collection over both. Not used by the other methods.
#' @return
#' - `logLik()`, `BIC()`: a vector with one value per model.
#' - `nobs()`: a number.
#' - `summary()`: an object of class `summary.NormalBlockCollection`.
#' - `print()`, `plot()`: `x` or the [ggplot2::ggplot] object, invisibly.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
#' fits
#' summary(fits)
#' logLik(fits)
#' BIC(fits)
#' nobs(fits)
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
