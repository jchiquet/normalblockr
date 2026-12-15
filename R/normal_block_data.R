#' Prepare the Data of a Normal-Block Model
#'
#' Gathers the responses and the covariates of a Normal-Block analysis in a
#' [NormalBlockData] object, the form [normal_block()],
#' [normal_block_cv()] and [normal_block_sequential()] work on. These
#' functions also accept the matrix of responses directly (with their own `X`
#' argument), and build this object themselves; building it once is worth it
#' when several analyses are run on the same data, since the computations
#' that do not depend on the number of clusters (least-squares fits,
#' zero-inflation regressions) are then shared by all of them.
#'
#' @param Y the responses: a numeric n x p matrix (or a data frame of
#'   numeric columns), possibly with missing values (see the section "Missing
#'   values" of [NormalBlockData]).
#' @param X the covariates: a numeric n x d matrix (e.g. built with
#'   [stats::model.matrix()]). `NULL` (the default) for an intercept only,
#'   i.e. no covariate effect beyond a mean per variable.
#' @param X0 the covariates of the zero-inflation probabilities, `NULL` (the
#'   default) for an intercept only, i.e. one probability per variable.
#' @param formula an optional formula selecting columns of `X` (and of `X0`
#'   after a `|`), e.g. `~ 0 + X1 | 1`.
#' @param scale whether to rescale each column of Y by its standard
#'   deviation: `NULL` (the default) for the model family's own default
#'   (rescaled for the variance-block family, raw for the mean-block one),
#'   `TRUE` or `FALSE` to force it (see [NormalBlockData]).
#' @param zeros an optional n x p 0/1 matrix of structural zeros, overriding
#'   the default `Y == 0`.
#' @return a [NormalBlockData] object.
#' @seealso [NormalBlockData] for the fields of the object and the choice of
#'   `scale`.
#' @examples
#' ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' ## responses and covariates
#' data <- normal_block_data(ex$Y, ex$X)
#' data
#' ## responses only: an intercept per variable
#' data0 <- normal_block_data(ex$Y)
#' fit <- normal_block(data0, blocks = 3, control = NB_control(verbose = FALSE))
#' @export
normal_block_data <- function(Y, X = NULL, X0 = NULL, formula = NULL, scale = NULL,
                              zeros = NULL) {
  ## Y itself is checked by NormalBlockData$new()
  if (!(is.matrix(Y) || is.data.frame(Y))) stop_arg("Y", "a numeric matrix", Y)
  if (is.null(X)) X <- matrix(1, nrow(Y), 1, dimnames = list(rownames(Y), "(Intercept)"))
  NormalBlockData$new(Y, X, X0 = X0, formula = formula, scale = scale, zeros = zeros)
}

## The data argument of the fitting functions: a NormalBlockData object, or
## the responses with their covariates `X`
as_normal_block_data <- function(data, X = NULL, arg = "data") {
  if (inherits(data, "NormalBlockData")) {
    if (!is.null(X))
      stop("`X` is only used with a matrix of responses; `", arg, "` is a NormalBlockData ",
           "object, which already holds its covariates.", call. = FALSE)
    return(data)
  }
  if (is.matrix(data) || is.data.frame(data)) return(normal_block_data(data, X))
  stop_arg(arg, "a matrix of responses or a NormalBlockData object", data)
}
