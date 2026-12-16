###############################################################################
## NB_control(heuristic = TRUE): the moment-based fit, without (V)EM, hence
## without likelihood, for every model of both families.
check_heuristic_fit <- function(model, Y) {
  expect_equal(model$inference_method, "heuristic")
  expect_true(is.na(model$loglik))
  expect_true(is.na(model$BIC))
  expect_equal(dim(model$fitted), dim(Y))
  expect_true(all(is.finite(model$fitted)))
  expect_length(model$clustering, ncol(Y))
}
heuristic <- NB_control(verbose = FALSE, heuristic = TRUE)

test_that("variance-block family: known or unknown clusters, zero-inflated or not", {
  for (zi in c(FALSE, TRUE)) {
    td <- readRDS(if (zi) "testdata/testdata_normal_zi.RDS" else "testdata/testdata_normal.RDS")
    data <- NormalBlockData$new(td$Y, td$X)
    C <- td$parameters$C
    for (blocks in list(C, ncol(C))) {
      set.seed(1)
      model <- normal_block(data, blocks, sparsity = 0.05, zero_inflation = zi, control = heuristic)
      check_heuristic_fit(model, td$Y)
      if (!is.matrix(blocks)) expect_equal(aricode::ARI(model$clustering, get_clusters(C)), 1)
    }
  }
  ## a sparsity path, with its StARS selection
  set.seed(1)
  path <- normal_block(data, C, sparsity = TRUE,
                       control = NB_control(verbose = FALSE, heuristic = TRUE, n_sparsity_penalties = 3,
                                            noise_covariance = "spherical"))
  path$stability_selection(n_subsamples = 2)
  check_heuristic_fit(path$get_best_model("StARS", stability = 0), td$Y)
})

test_that("mean-block family: known or unknown clusters, zero-inflated or not", {
  td <- readRDS("testdata/testdata_normal_mean_block_zi.RDS")
  data <- NormalBlockData$new(td$Yzi, td$X)
  truth <- get_clusters(td$C)
  for (zi in c(FALSE, TRUE)) for (blocks in list(td$C, 3)) {
    set.seed(1)
    model <- normal_block(data, blocks, model = "mean", zero_inflation = zi, control = heuristic)
    check_heuristic_fit(model, td$Yzi)
    expect_equal(model$criteria$niter, 0)
  }
})

test_that("a heuristic q-collection is fitted without refine(), which refuses it", {
  td <- readRDS("testdata/testdata_normal.RDS")
  set.seed(1)
  coll <- normal_block(NormalBlockData$new(td$Y, td$X), 2:4, control = heuristic)
  for (model in coll$models) check_heuristic_fit(model, td$Y)
  expect_error(coll$refine(), "heuristic")
  expect_error(coll$get_best_model("BIC"), "heuristic")
})

test_that("the variance-block heuristic estimates d and Sigma_q by moments", {
  td  <- readRDS("testdata/testdata_normal.RDS")
  dat <- normal_block_data(td$Y, td$X, scale = FALSE)
  C   <- td$parameters$C
  S   <- cov(dat$ols_fit()$R)
  ## the covariance of two clusters: the mean covariance of their variables,
  ## the variances left out
  off <- S; diag(off) <- 0
  sizes <- colSums(C)
  expected <- crossprod(C, off %*% C) / (tcrossprod(sizes) - diag(sizes))
  ## d_j: what remains of the variance of variable j, floored at a small share
  d <- pmax(diag(S) - as.vector(C %*% diag(expected)), 0.05 * diag(S))
  for (noise in c("diagonal", "spherical")) {
    m <- normal_block(dat, C, control = NB_control(verbose = FALSE, heuristic = TRUE,
                                                   noise_covariance = noise))
    expect_equal(unname(sigma(m)), unname(expected), tolerance = 1e-8)
    expect_equal(1 / m$model_par$dm1,
                 if (noise == "diagonal") d else rep(mean(d), length(d)), tolerance = 1e-8)
  }
  ## far closer to the true variances than the whole residual variances
  m <- normal_block(dat, C, control = NB_control(verbose = FALSE, heuristic = TRUE))
  D <- td$parameters$D
  expect_lt(median(abs(1 / m$model_par$dm1 - D) / D), 0.5)
  expect_lt(median(abs(1 / m$model_par$dm1 - D) / D), median(abs(diag(S) - D) / D) / 2)
})
