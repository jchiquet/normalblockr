## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  SEQUENTIAL MEAN-THEN-VARIANCE FIT ##################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' Cluster Variables in the Mean, then in the Residual Covariance
#'
#' Fits the two model families one after the other: a mean-block model
#' ([NormalBlockMeanBase]) groups the variables by how they respond to the
#' covariates, then a variance-block model ([NormalBlockVarBase]) groups the
#' residuals of that fit by how they co-vary. The two answer different
#' questions and generally return unrelated partitions, so running both is
#' often more informative than choosing one.
#'
#' The second stage uses an intercept-only design on purpose: the covariate
#' effects have already been removed by the first stage.
#'
#' This is a heuristic two-stage estimator, not a joint model.
#'
#' @param data the responses Y: a numeric n x p matrix (or a data frame of
#' numeric columns), with the covariates in `X`; or a [NormalBlockData]
#' object, built by [normal_block_data()], holding both.
#' @param X the covariates (a numeric n x d matrix) when `data` is a matrix
#' of responses; `NULL` (the default) for an intercept only. Not used when
#' `data` is a [NormalBlockData] object.
#' @param blocks_mean number of clusters for the mean-block stage: an integer,
#' a vector of integers to explore, or a p x q indicator matrix. It can also be
#' a mean-block model or collection already fitted on `data` (by
#' `normal_block(data, ..., model = "mean")`), in which case the first stage
#' is not refitted: a collection is reduced to its best model by `crit`.
#' @param blocks_var idem for the variance-block stage, run on the residuals
#' @param crit criterion used to pick a model when a range is explored,
#' "ICL" (the default) or "BIC"
#' @param zero_inflation whether Y carries structural zeros. Both stages are
#' then zero-inflated, sharing the same mask: the second one would otherwise
#' re-derive it from residuals, which are never exactly zero.
#' @param control_mean control list for the mean-block stage, see [NB_control()]
#' @param control_var control list for the variance-block stage
#' @return an object of class `normal_block_sequential`, a list with the fitted
#' `mean` and `var` models and the residual matrix `residuals` handed from one
#' stage to the other.
#' @examples
#' ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
#' fit
#' @importFrom stats fitted
#' @export
normal_block_sequential <- function(data, blocks_mean, blocks_var,
                                    crit = c("ICL", "BIC"),
                                    zero_inflation = FALSE,
                                    control_mean = NB_control(verbose = FALSE),
                                    control_var  = NB_control(verbose = FALSE),
                                    X = NULL) {
  data <- as_normal_block_data(data, X)
  crit <- match.arg(crit)
  check_flag(zero_inflation)
  check_control(control_mean, "control_mean")
  check_control(control_var, "control_var")

  pick <- function(fit) if (isNBcollection(fit)) fit$get_best_model(crit) else fit

  fit_mean <- if (is_mean_fit(blocks_mean)) {
    fitted_mean_stage(blocks_mean, data, zero_inflation, pick)
  } else {
    pick(normal_block(data, blocks_mean, model = "mean",
                      zero_inflation = zero_inflation, control = control_mean))
  }
  residuals <- data$Y_original - fitted(fit_mean)

  intercept <- matrix(1, data$n, 1, dimnames = list(NULL, "(Intercept)"))
  ## same scale request as the original data: NULL lets each family apply its own default
  data_var  <- NormalBlockData$new(residuals, intercept, zeros = data$zeros, scale = data$scale)
  fit_var   <- pick(normal_block(data_var, blocks_var,
                                 zero_inflation = zero_inflation, control = control_var))

  structure(list(mean = fit_mean, var = fit_var, residuals = residuals),
            class = "normal_block_sequential")
}

## A mean-block model or collection handed to normal_block_sequential() as its
## first stage
is_mean_fit <- function(x) {
  inherits(x, "NormalBlockMeanBase") ||
    (isNBcollection(x) && length(x$models) > 0 && inherits(x$models[[1]], "NormalBlockMeanBase"))
}

## Checks that an already fitted first stage matches `data` and
## `zero_inflation`, and reduces a collection to its best model
fitted_mean_stage <- function(fit, data, zero_inflation, pick) {
  model <- if (isNBcollection(fit)) fit$models[[1]] else fit
  stopifnot(
    "the mean-block fit must have been obtained on `data` (same observations and variables)" =
      model$data$n == data$n && model$data$p == data$p &&
      isTRUE(all.equal(model$data$Y_original, data$Y_original, check.attributes = FALSE)),
    "`zero_inflation` must match the mean-block fit" =
      zero_inflation == model$zero_inflation
  )
  pick(fit)
}

#' Methods for a Sequential Mean-then-Variance Fit
#'
#' The usual methods for a fit of [normal_block_sequential()]. Each stage,
#' extracted by [stage()], is a model ([normal_block_models]).
#'
#' @details
#' - `fitted()`: the sum of the fitted values of the two stages.
#'   `residuals()` returns `Y - fitted(object)`; those of the first stage
#'   alone are `residuals(stage(object, "mean"))`.
#' - `nobs()`: the number of observations n.
#' - `print()`, `summary()`: both stages and, when \pkg{aricode} is
#'   available, the adjusted Rand index between their partitions.
#' - `plot()`: the number of variables in each pair of a mean-block cluster
#'   and a variance-block cluster.
#'
#' @param object,x a fit of [normal_block_sequential()]; for
#' `print.summary.normal_block_sequential()`, the output of `summary()`.
#' @param ... not used, only here for S3 compatibility
#' @return
#' - `fitted()`, `residuals()`: an n x p matrix.
#' - `nobs()`: a number.
#' - `summary()`: an object of class `summary.normal_block_sequential`.
#' - `print()`, `plot()`: `x` or the [ggplot2::ggplot] object, invisibly.
#' @examples
#' ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
#' data <- normal_block_data(ex$Y, ex$X)
#' fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
#' fit
#' summary(fit)
#' head(fitted(fit)[, 1:5])
#' head(residuals(fit)[, 1:5])
#' nobs(fit)
#' plot(fit)
#' @name sequential_methods
NULL

#' @rdname sequential_methods
#' @export
print.normal_block_sequential <- function(x, ...) {
  cat("A sequential mean-then-variance normal-block fit\n")
  cat("===========================================================================\n")
  cat_wrapped(paste(x$mean$q, "clusters --", x$mean$who_am_I), label = "  mean-block stage    : ", indent = 24)
  cat_wrapped(paste(x$var$q, "clusters --", x$var$who_am_I), label = "  variance-block stage: ", indent = 24)
  ari <- partition_ari(x)
  if (!is.na(ari))
    cat("  ARI between the two partitions:", round(ari, 3),
        "\n  (near 0 means the two structures are unrelated, as is usual)\n")
  cat("===========================================================================\n")
  cat("* Each stage: stage(x, \"mean\"), stage(x, \"var\")\n")
  cat("* Both stages: n_clusters(), clustering(), cluster_sizes(), summary(), plot()\n")
  cat("* Whole fit: fitted(), residuals()\n")
  invisible(x)
}

# ARI between the partitions of the two stages, NA without aricode
partition_ari <- function(x) {
  if (!requireNamespace("aricode", quietly = TRUE)) return(NA_real_)
  aricode::ARI(x$mean$clustering, x$var$clustering)
}

#' @rdname sequential_methods
#' @export
fitted.normal_block_sequential <- function(object, ...) {
  fitted(object$mean) + fitted(object$var)
}

#' @rdname sequential_methods
#' @export
residuals.normal_block_sequential <- function(object, ...) {
  object$residuals - fitted(object$var)
}

#' @rdname sequential_methods
#' @export
summary.normal_block_sequential <- function(object, ...) {
  structure(list(mean = summary(object$mean), var = summary(object$var),
                 ARI = partition_ari(object)),
            class = "summary.normal_block_sequential")
}

#' @rdname sequential_methods
#' @export
print.summary.normal_block_sequential <- function(x, ...) {
  cat("Mean-block stage\n")
  print(x$mean)
  cat("\nVariance-block stage, fitted on the residuals of the first one\n")
  print(x$var)
  if (!is.na(x$ARI))
    cat("\nARI between the two partitions:", round(x$ARI, 3), "\n")
  invisible(x)
}

#' @rdname sequential_methods
#' @export
plot.normal_block_sequential <- function(x, ...) {
  tab <- as.data.frame(table(mean = factor(x$mean$clustering, seq_len(x$mean$q)),
                             var  = factor(x$var$clustering, seq_len(x$var$q))))
  p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$var, y = .data$mean, fill = .data$Freq)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = .data$Freq), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#00BFC4", name = "variables") +
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::labs(x = "variance-block cluster", y = "mean-block cluster") +
    ggplot2::theme_bw() + ggplot2::theme(panel.grid = ggplot2::element_blank())
  print(p)
  invisible(p)
}
