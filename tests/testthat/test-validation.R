###############################################################################
## Exercises the stopifnot() input-validation checks throughout the package.
## These guard against silent misuse (mismatched dimensions, malformed
## clustering proposals, ...) and had zero regression coverage before -- two
## of them were previously broken (a `stopifnot(...) |> try()` that silently
## swallowed the error, and a dead `!q` condition) and went unnoticed.
set.seed(7)
ex <- generate_normal_block_var_data(n = 40, p = 8, d = 1, q = 2)

test_that("NormalBlockData validates its inputs", {
  expect_error(NormalBlockData$new(ex$Y, ex$X[1:10, , drop = FALSE]), "same number of rows")
  expect_error(NormalBlockData$new(as.vector(ex$Y), ex$X), "`Y` must be a numeric matrix")
  expect_error(NormalBlockData$new(ex$Y, letters[1:40]), "`X` must be a numeric matrix")
  df <- as.data.frame(ex$Y); df[[1]] <- letters[seq_len(nrow(df))]
  expect_error(NormalBlockData$new(df, ex$X), "non-numeric columns")
  expect_error(NormalBlockData$new(ex$Y, ex$X, formula = "X1 + X2"), "should start with")
})

test_that("NormalBlockVarKnownClusters validates the clustering matrix C", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  expect_error(NormalBlockVarKnownClusters$new(data, C = as.data.frame(ex$parameters$C)), "`C` must be a p x q indicator matrix")
  expect_error(NormalBlockVarKnownClusters$new(data, C = ex$parameters$C[-1, ]), "`C` must have one row per variable")
  C_empty <- cbind(ex$parameters$C, 0)
  expect_error(NormalBlockVarKnownClusters$new(data, C = C_empty), "empty clusters")
})

test_that("clustering_init proposals are validated for unknown-clusters models", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  expect_error(
    NormalBlockVarUnknownClusters$new(data, 2, control = NB_control(clustering_init = rep(1, 3))),
    "match the number of Y's columns"
  )
  expect_error(
    NormalBlockVarUnknownClusters$new(data, 3, control = NB_control(clustering_init = rep(1:2, 4))),
    "number of clusters .* must be equal to q"
  )
})

test_that("NormalBlockVarCollectionClusters validates the list of candidate block counts", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  expect_error(NormalBlockVarCollectionClusters$new(data, c(2, 2, 3)), "only be present once")
  expect_error(NormalBlockVarCollectionClusters$new(data, c(2, 3, 100)), "more blocks than there are entities")
})

test_that("NormalBlockVarCollectionSparsity validates blocks and sparsity_penalties", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  expect_error(NormalBlockVarCollectionSparsity$new(data, blocks = c(2, 3)), "clustering matrix or a fixed number")
  expect_error(
    NormalBlockVarCollectionSparsity$new(data, blocks = 2,
                                         control = modifyList(NB_control(), list(sparsity_penalties = c(-1, 0.1)))),
    "strictly positive"
  )
})

test_that("known-cluster models check that C has one row per variable", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  C_short <- ex$parameters$C[-1, ]
  for (cls in list(NormalBlockVarKnownClusters, ZINormalBlockVarKnownClusters,
                   NormalBlockMeanKnownClusters, ZINormalBlockMeanKnownClusters))
    expect_error(cls$new(data, C = C_short), "one row per variable")
})

test_that("normal_block() and NB_control() refuse malformed arguments", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  expect_error(normal_block(data, blocks = c(1, 2, 1, 2, 1, 2, 1, 2)), "vector of cluster labels")
  expect_error(NB_control(noise_covariance = "block"), "noise_covariance must be one of")
  expect_error(NB_control(clustering_init = "random"), "must name a known heuristic")
  expect_error(normal_block(data, blocks = 2, model = "var",
                            control = NB_control(verbose = FALSE, noise_covariance = "full")),
               "only applies to mean-block models")
  expect_error(normal_block(data, blocks = 2:3, control = NB_control(clustering_init = list(rep(1:2, 4)))))
})

test_that("an initial clustering given as probabilities may have a nearly empty cluster", {
  set.seed(2)
  ex <- generate_normal_block_var_data(n = 40, p = 12, d = 1, q = 3)
  d  <- NormalBlockData$new(ex$Y, ex$X)
  tau <- ex$parameters$C * (1 - 2e-3) + 1e-3
  tau[, 3] <- 1e-4; tau <- tau / rowSums(tau)   # cluster 3 carries less than one variable
  expect_lt(sum(tau[, 3]), 1)
  m <- NormalBlockVarUnknownClusters$new(d, 3, control = NB_control(clustering_init = tau, fixed_tau = TRUE, verbose = FALSE))
  expect_no_error(m$optimize(NB_control(fixed_tau = TRUE, verbose = FALSE)))
  ## an indicator matrix still needs a member in every cluster
  C <- ex$parameters$C; C[, 3] <- 0
  expect_error(NormalBlockVarUnknownClusters$new(d, 3, control = NB_control(clustering_init = C)), "empty clusters")
})

test_that("NormalBlockData accepts missing values in Y only, refuses infinite values, and converts data frames", {
  Y_na <- ex$Y; Y_na[3, 2] <- NA
  expect_true(NormalBlockData$new(Y_na, ex$X)$has_missing)
  Y_na[, 2] <- NA
  expect_error(NormalBlockData$new(Y_na, ex$X), "`Y` has columns with no observed value")
  X_na <- ex$X; X_na[1, 1] <- NaN
  expect_error(NormalBlockData$new(ex$Y, X_na), "`X` has missing values, which are only handled in Y")
  Y_inf <- ex$Y; Y_inf[1, 1] <- Inf
  expect_error(NormalBlockData$new(Y_inf, ex$X), "`Y` has infinite values")
  from_df <- NormalBlockData$new(as.data.frame(ex$Y), as.data.frame(ex$X))
  expect_equal(unname(from_df$Y), unname(NormalBlockData$new(ex$Y, ex$X)$Y))
})

test_that("normal_block() checks its arguments before fitting", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  ctrl <- NB_control(verbose = FALSE)
  ## the calls quoted by the JSS editors
  expect_error(normal_block(data, blocks = 0, control = ctrl), "between 1 and the number of variables")
  expect_error(normal_block(data, blocks = -2, control = ctrl), "between 1 and the number of variables")
  expect_error(normal_block(data, blocks = 2.5, control = ctrl), "whole numbers of clusters")
  expect_error(normal_block(data, blocks = "a", control = ctrl), "`blocks` must be a number of clusters")
  ## other arguments
  expect_error(normal_block(list(ex$Y), blocks = 2, control = ctrl), "matrix of responses or a NormalBlockData")
  expect_error(normal_block(data, X = ex$X, blocks = 2, control = ctrl), "already holds its covariates")
  expect_error(normal_block(data, blocks = 9, control = ctrl), "between 1 and the number of variables")
  expect_error(normal_block(data, blocks = c(2, NA), control = ctrl), "whole numbers of clusters")
  expect_error(normal_block(data, blocks = 2, sparsity = -1, control = ctrl), "`sparsity` must be a penalty")
  expect_error(normal_block(data, blocks = 2, sparsity = c(0.1, 0.2), control = ctrl), "`sparsity` must be a penalty")
  expect_error(normal_block(data, blocks = 2, zero_inflation = "yes", control = ctrl), "`zero_inflation` must be TRUE or FALSE")
  expect_error(normal_block(data, blocks = 2, control = list()), "built with NB_control")
  expect_error(normal_block(data, blocks = 2, control = list(verbose = FALSE)), "built with NB_control")
  ## a known clustering must be an indicator matrix
  C <- ex$parameters$C
  expect_error(normal_block(data, blocks = C * 0.5, control = ctrl), "indicator matrix")
  expect_error(normal_block(data, blocks = C[-1, ], control = ctrl), "one row per variable")
  expect_error(normal_block(data, blocks = cbind(C, 0), control = ctrl), "empty clusters")
  ## FALSE is read as no penalty
  expect_no_error(normal_block(data, blocks = C, sparsity = FALSE, control = ctrl))
})

test_that("NB_control() checks each of its arguments", {
  expect_error(NB_control(niter = -1), "`niter` must be a whole number, at least 1")
  expect_error(NB_control(niter = 2.5), "`niter` must be a whole number")
  expect_error(NB_control(fixed_point_niter = 0), "`fixed_point_niter` must be a whole number")
  expect_error(NB_control(threshold = NA), "`threshold` must be a finite number")
  expect_error(NB_control(min_ratio = 2), "`min_ratio` must be a number in \\(0, 1\\)")
  expect_error(NB_control(min_ratio = 0), "`min_ratio` must be a number in \\(0, 1\\)")
  expect_error(NB_control(n_sparsity_penalties = 0), "`n_sparsity_penalties` must be a whole number")
  expect_error(NB_control(sparsity_penalties = c(0.1, -1)), "`sparsity_penalties` must be a vector of penalties")
  expect_error(NB_control(sparsity_weights = matrix(1:4, 2)), "`sparsity_weights` must be a symmetric matrix")
  expect_error(NB_control(sparsity_weights = -diag(2)), "`sparsity_weights` must be a symmetric matrix")
  expect_error(NB_control(verbose = "yes"), "`verbose` must be TRUE or FALSE")
  expect_error(NB_control(fixed_tau = NA), "`fixed_tau` must be TRUE or FALSE")
  expect_error(NB_control(heuristic = 1), "`heuristic` must be TRUE or FALSE")
  expect_error(NB_control(refine = c(TRUE, FALSE)), "`refine` must be TRUE or FALSE")
  expect_error(NB_control(acceleration = "on"), "`acceleration` must be TRUE or FALSE")
  ## a negative threshold is legitimate: it runs exactly `niter` iterations
  expect_no_error(NB_control(threshold = -1))
  expect_no_error(NB_control(acceleration = NULL, sparsity_weights = 1 - diag(3)))
})

test_that("the other exported functions check their arguments", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  ctrl <- NB_control(verbose = FALSE)
  expect_error(normal_block_cv(list(ex$Y), blocks = 2), "matrix of responses or a NormalBlockData")
  expect_error(normal_block_cv(data, blocks = 2, folds = 1), "`folds` must be a whole number, at least 2")
  expect_error(normal_block_cv(data, blocks = 2, folds = 100), "cannot exceed the number of observations")
  expect_error(normal_block_cv(data, blocks = 0), "between 1 and the number of variables")
  expect_error(normal_block_cv(data, blocks = 2, control = list()), "built with NB_control")
  expect_error(normal_block_sequential(list(ex$Y), 2, 2), "matrix of responses or a NormalBlockData")
  expect_error(normal_block_sequential(data, 2, 2, zero_inflation = NA), "`zero_inflation` must be TRUE or FALSE")
  expect_error(normal_block_sequential(data, 2, 2, control_var = list()), "`control_var` must be built with NB_control")
  expect_error(generate_normal_block_var_data(n = 0), "`n` must be a whole number")
  expect_error(generate_normal_block_var_data(p = 5, q = 6), "`q` cannot exceed")
  expect_error(generate_normal_block_var_data(kappa = 2), "`kappa` must be a probability")
  expect_error(generate_normal_block_var_data(range_D = c(-1, 1)), "`range_D` must be two positive numbers")
  expect_error(generate_normal_block_mean_data(SNR = -1), "`SNR` must be a number above 0")
  expect_error(generate_normal_block_mean_data(q = 3, alpha = c(0.5, 0.5)), "`alpha` must give one positive proportion")
})

test_that("the user-facing methods of collections check their arguments", {
  data <- NormalBlockData$new(ex$Y, ex$X)
  ctrl <- NB_control(verbose = FALSE, refine = FALSE)
  fits <- normal_block(data, blocks = 1:2, control = ctrl)
  expect_error(fits$refine(trial_niter = 0), "`trial_niter` must be a whole number")
  expect_error(fits$refine(directions = "swap"), "should be one of")
  path <- normal_block(data, blocks = 2, sparsity = TRUE,
                       control = NB_control(verbose = FALSE, n_sparsity_penalties = 3))
  expect_error(path$get_best_model("StARS", stability = 2), "`stability` must be a number in \\[0, 1\\]")
  expect_error(path$stability_selection(n_subsamples = 0), "`n_subsamples` must be a whole number")
  expect_error(path$stability_selection(subsamples = list(c(0, 1))), "`subsamples` must be a list")
})
