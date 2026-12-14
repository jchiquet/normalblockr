## Missing values in Y: the models are fitted on the observed entries only,
## through the masked (V)EM of the zero-inflated models.
set.seed(21)
ex   <- generate_normal_block_var_data(n = 80, p = 15, d = 1, q = 3)
miss <- matrix(runif(length(ex$Y)) < 0.15, nrow(ex$Y))
miss[1, ] <- FALSE; miss[, 1] <- FALSE
Y_na <- ex$Y; Y_na[miss] <- NA
ctrl <- NB_control(verbose = FALSE)

test_that("NormalBlockData keeps the missing values apart from the zeros", {
  data <- NormalBlockData$new(Y_na, ex$X, scale = TRUE)
  expect_true(data$has_missing)
  expect_equal(data$missing, 1 * miss, ignore_attr = TRUE)
  expect_true(all(data$Y[miss] == 0))
  expect_true(all(is.na(data$Y_original[miss])))
  expect_equal(data$zeros_bar, 1 - 1 * miss, ignore_attr = TRUE)
  expect_equal(data$gaussian_mask(FALSE), 1 - 1 * miss, ignore_attr = TRUE)
  expect_equal(data$Y_scale, apply(Y_na, 2, sd, na.rm = TRUE))
  expect_output(print(data), "missing values in Y")
  expect_false(NormalBlockData$new(ex$Y, ex$X)$has_missing)
})

test_that("a model on data with missing values is the masked model without zero-inflation", {
  data <- NormalBlockData$new(Y_na, ex$X, scale = FALSE)
  ## the same number of iterations for both: their objectives differ by the
  ## zero-inflation term, hence a relative stopping rule stops them apart
  fixed <- NB_control(verbose = FALSE, niter = 30, threshold = -1)
  model <- normal_block(data, blocks = ex$parameters$C, control = fixed)
  expect_false(model$zero_inflation)
  expect_false("kappa" %in% model$penalty_terms$group)
  ## same Gaussian part as a zero-inflated model whose zeros are the missing entries
  Y0 <- Y_na; Y0[miss] <- 0
  zi <- normal_block(NormalBlockData$new(Y0, ex$X, scale = FALSE, zeros = 1 * miss),
                     blocks = ex$parameters$C, zero_inflation = TRUE, control = fixed)
  expect_equal(model$model_par$B, zi$model_par$B, tolerance = 1e-6)
  expect_equal(model$model_par$dm1, zi$model_par$dm1, tolerance = 1e-6)
  expect_equal(model$model_par$Omega, zi$model_par$Omega, tolerance = 1e-6)
})

test_that("fitted() predicts the missing entries, residuals() leaves them out", {
  data <- NormalBlockData$new(Y_na, ex$X)
  model <- normal_block(data, blocks = 3, control = ctrl)
  expect_false(anyNA(fitted(model)))
  expect_true(all(is.na(residuals(model)[miss])))
  expect_equal((fitted(model) + residuals(model))[!miss], ex$Y[!miss])
  ## the prediction uses the other entries of the row: better than the column means
  col_means <- matrix(colMeans(Y_na, na.rm = TRUE), nrow(Y_na), ncol(Y_na), byrow = TRUE)
  expect_lt(mean((fitted(model)[miss] - ex$Y[miss])^2), mean((col_means[miss] - ex$Y[miss])^2))
  wbc <- within_block_correlations(model)
  expect_false(anyNA(wbc$mean_cor[wbc$size > 1]))
})

test_that("the functions on collections run with missing values", {
  data <- NormalBlockData$new(Y_na, ex$X)
  fits <- normal_block(data, blocks = 2:4, control = ctrl)
  expect_true(all(vapply(fits$models, function(m) !m$zero_inflation, logical(1))))
  expect_true(is.finite(BIC(best_model(fits))))
  path <- normal_block(data, blocks = ex$parameters$C, sparsity = TRUE,
                       control = NB_control(verbose = FALSE, n_sparsity_penalties = 4, threshold = 1e-3))
  set.seed(1)
  expect_no_error(stability_selection(path, n_subsamples = 3))
  set.seed(2)
  cv <- normal_block_cv(data, blocks = 2:3, folds = 3)
  expect_true(all(is.finite(cv$loglik)))
})

test_that("heldout_loglik() uses the observed entries of the new rows", {
  model <- normal_block(NormalBlockData$new(ex$Y, ex$X), blocks = ex$parameters$C, control = ctrl)
  full <- heldout_loglik(model, NormalBlockData$new(ex$Y, ex$X, check_constant = FALSE), per_observation = TRUE)
  part <- heldout_loglik(model, NormalBlockData$new(Y_na, ex$X, check_constant = FALSE), per_observation = TRUE)
  complete <- rowSums(miss) == 0
  expect_equal(part[complete], full[complete])
  expect_true(all(is.finite(part)))
})

test_that("mean-block models take missing values with a diagonal or spherical Sigma only", {
  set.seed(5)
  em <- generate_normal_block_mean_data(n = 60, p = 12, d = 1, q = 3)
  Ym <- em$Y; Ym[miss[1:60, 1:12]] <- NA
  dm <- NormalBlockData$new(Ym, em$X)
  model <- normal_block(dm, blocks = em$parameters$C, model = "mean", control = ctrl)
  expect_false(anyNA(coef(model)))
  expect_error(normal_block(dm, blocks = 3, model = "mean", sparsity = 0.1, control = ctrl),
               "not available for mean-block models fitted on data with missing values")
  expect_error(normal_block(dm, blocks = 3, model = "mean",
                            control = NB_control(verbose = FALSE, noise_covariance = "full")),
               "only support noise_covariance = 'diagonal' or 'spherical'")
  expect_error(normal_block(dm, blocks = 3, model = "mean", sparsity = TRUE, control = ctrl),
               "not available with missing values")
  fit <- normal_block_sequential(dm, blocks_mean = 3, blocks_var = 2)
  expect_equal(unname(n_clusters(fit)), c(3, 2))
})

test_that("zero-inflated models with missing values fit kappa on the observed entries", {
  Yz <- ex$Y; Yz[runif(length(Yz)) < 0.2] <- 0; Yz[miss] <- NA
  data <- NormalBlockData$new(Yz, ex$X)
  model <- normal_block(data, blocks = ex$parameters$C, zero_inflation = TRUE, control = ctrl)
  expect_true(model$zero_inflation)
  ## an intercept-only X0: kappa is the proportion of zeros among the observed entries
  expect_equal(model$model_par$kappa[1, ], colMeans(Yz == 0, na.rm = TRUE), tolerance = 1e-6,
               ignore_attr = TRUE)
  expect_equal(sum(fitted(model)[!miss & Yz == 0]), 0)
})
