## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CHECKS OF THE ARGUMENTS OF EXPORTED FUNCTIONS ######
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## Each check stops with a message naming the argument, what was expected and
## what was received, and returns its (possibly normalized) value invisibly.

# A short description of a value, for error messages
describe_value <- function(x) {
  if (is.null(x)) return("NULL")
  if (is.matrix(x)) return(paste0("a ", nrow(x), " x ", ncol(x), " ", typeof(x), " matrix"))
  if (is.data.frame(x)) return("a data frame")
  if (is.list(x)) return("a list")
  if (length(x) == 1) return(deparse1(x))
  paste0("a ", typeof(x), " vector of length ", length(x))
}

stop_arg <- function(arg, expected, x) {
  stop("`", arg, "` must be ", expected, ", not ", describe_value(x), ".", call. = FALSE)
}

is_whole <- function(x) is.numeric(x) && all(is.finite(x)) && all(abs(x - round(x)) < 1e-8)

# a single TRUE or FALSE
check_flag <- function(x, arg = deparse(substitute(x))) {
  if (!(isTRUE(x) || isFALSE(x))) stop_arg(arg, "TRUE or FALSE", x)
  invisible(x)
}

# a single whole number, at least `min`
check_count <- function(x, arg = deparse(substitute(x)), min = 1) {
  if (!(length(x) == 1 && is_whole(x) && x >= min))
    stop_arg(arg, paste("a whole number, at least", min), x)
  invisible(as.integer(round(x)))
}

# a single finite number, within the given bounds
check_number <- function(x, arg = deparse(substitute(x)), lower = -Inf, upper = Inf,
                         open = FALSE) {
  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) &&
    (if (open) x > lower && x < upper else x >= lower && x <= upper)
  if (!ok) {
    expected <- if (is.infinite(lower) && is.infinite(upper)) "a finite number"
      else if (is.infinite(upper)) paste(if (open) "a number above" else "a number, at least", lower)
      else paste0("a number in ", if (open) "(" else "[", lower, ", ", upper, if (open) ")" else "]")
    stop_arg(arg, expected, x)
  }
  invisible(x)
}

# a matrix (or a data frame) of finite numbers, returned as a numeric matrix
check_numeric_matrix <- function(x, arg = deparse(substitute(x)), allow_na = FALSE) {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, logical(1))))
      stop("`", arg, "` must be a numeric matrix; the data frame given has non-numeric columns.",
           call. = FALSE)
    x <- as.matrix(x)
  }
  if (!(is.matrix(x) && (is.numeric(x) || is.logical(x))))
    stop_arg(arg, "a numeric matrix", x)
  if (!allow_na && anyNA(x))
    stop("`", arg, "` has missing values, which are only handled in Y.", call. = FALSE)
  if (allow_na && any(colSums(!is.na(x)) == 0))
    stop("`", arg, "` has columns with no observed value.", call. = FALSE)
  if (any(is.infinite(x))) stop("`", arg, "` has infinite values.", call. = FALSE)
  storage.mode(x) <- "double"
  x
}

# a NormalBlockData object
check_data <- function(data, arg = "data") {
  if (inherits(data, "NormalBlockData")) return(invisible(data))
  if (is.matrix(data) || is.data.frame(data))
    stop("`", arg, "` must be a NormalBlockData object, not ", describe_value(data),
         ". Build it with NormalBlockData$new(Y, X), X holding the covariates ",
         "(a column of ones for an intercept only).", call. = FALSE)
  stop_arg(arg, "a NormalBlockData object", data)
}

# a list built by NB_control()
check_control <- function(control, arg = "control") {
  if (!(is.list(control) && all(names(formals(NB_control)) %in% names(control))))
    stop("`", arg, "` must be built with NB_control(), e.g. NB_control(verbose = FALSE).",
         call. = FALSE)
  invisible(control)
}

# the `blocks` argument of normal_block(): a p x q indicator matrix, or one
# or several distinct numbers of clusters between 1 and p
check_blocks <- function(blocks, p, arg = "blocks") {
  if (is.matrix(blocks)) {
    if (!is.numeric(blocks) || anyNA(blocks) || !all(blocks %in% c(0, 1)) ||
        any(abs(rowSums(blocks) - 1) > 0))
      stop("`", arg, "`, given as a matrix, must be a p x q indicator matrix: entries 0 or 1, ",
           "one 1 per row (e.g. model.matrix(~ 0 + factor(labels))).", call. = FALSE)
    if (nrow(blocks) != p)
      stop("`", arg, "` must have one row per variable (", p, "), not ", nrow(blocks), ".",
           call. = FALSE)
    if (any(colSums(blocks) == 0))
      stop("`", arg, "` has empty clusters (columns without any 1).", call. = FALSE)
    return(invisible(blocks))
  }
  if (!(is.numeric(blocks) && length(blocks) >= 1))
    stop_arg(arg, "a number of clusters, a vector of them, or a p x q indicator matrix", blocks)
  if (length(blocks) > 1 && anyDuplicated(blocks))
    stop("`", arg, "` looks like a vector of cluster labels; a known clustering must be passed ",
         "as a p x q indicator matrix (e.g. model.matrix(~ 0 + factor(labels))). A numeric ",
         "vector is read as the range of cluster counts to explore, so its values must be ",
         "distinct.", call. = FALSE)
  if (!is_whole(blocks) || any(blocks < 1) || any(blocks > p))
    stop("`", arg, "` must hold whole numbers of clusters between 1 and the number of ",
         "variables (", p, "), not ", paste(format(blocks), collapse = ", "), ".", call. = FALSE)
  invisible(blocks)
}

# the `sparsity` argument of normal_block(): a penalty, or TRUE for a path
check_sparsity <- function(sparsity, arg = "sparsity") {
  if (isTRUE(sparsity)) return(TRUE)
  if (isFALSE(sparsity)) return(0)
  if (!(is.numeric(sparsity) && length(sparsity) == 1 && is.finite(sparsity) && sparsity >= 0))
    stop_arg(arg, "a penalty (a number, at least 0) or TRUE for a path of penalties", sparsity)
  sparsity
}
