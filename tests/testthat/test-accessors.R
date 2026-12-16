## Accessors and functions equivalent to the R6 methods: they must return the
## R6 fields, or call the R6 methods, of every kind of object.
set.seed(11)
ex   <- generate_normal_block_var_data(n = 60, p = 12, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
ctrl <- NB_control(verbose = FALSE)

test_that("the accessors of a model return its fields", {
  model <- normal_block(data, blocks = 3, control = ctrl)
  expect_equal(n_clusters(model), model$q)
  expect_equal(clustering(model), model$clustering)
  expect_equal(unname(memberships(model)), unname(model$memberships))
  expect_equal(dim(memberships(model)), c(12, 3))
  expect_equal(cluster_sizes(model), model$cluster_sizes)
  expect_equal(n_edges(model), model$n_edges)
  expect_equal(criteria(model), model$criteria)
  expect_equal(nobs(model), 60)
  expect_equal(residuals(model), ex$Y - fitted(model), ignore_attr = TRUE)
  expect_equal(latent_network(model, "support"), model$latent_network("support"))
  expect_equal(within_block_correlations(model), model$within_block_correlations())
  expect_equal(heldout_loglik(model, data), model$heldout_loglik(data))
  expect_length(heldout_loglik(model, data, per_observation = TRUE), 60)
  expect_s3_class(plot_network(model, plot = FALSE), "igraph")
})

test_that("the accessors of a collection over q return one value per model", {
  fits <- normal_block(data, blocks = 2:4, control = NB_control(verbose = FALSE, refine = FALSE))
  expect_equal(n_clusters(fits), c(2, 3, 4))
  expect_equal(n_edges(fits), fits$criteria$n_edges)
  expect_equal(nrow(criteria(fits)), 3)
  expect_equal(nobs(fits), 60)
  expect_equal(logLik(fits), fits$criteria$loglik)
  expect_equal(BIC(fits), fits$criteria$BIC)
  cl <- clustering(fits)
  expect_named(cl, c("q=2", "q=3", "q=4"))
  expect_equal(cl[["q=3"]], fits$get_model(3)$clustering)
  ## selection
  expect_equal(n_clusters(best_model(fits)), fits$get_best_model()$q)
  expect_equal(n_clusters(best_model(fits, "BIC")), fits$get_best_model("BIC")$q)
  expect_identical(pick_model(fits, q = 2), fits$get_model(2))
  expect_error(pick_model(fits), "`q` is needed")
  expect_error(pick_model(fits, q = 2.5), "`q` must be a whole number")
  expect_warning(pick_model(fits, q = 2, sparsity = 0.1), "`sparsity` is ignored")
  ## refine() works in place and returns the collection
  expect_identical(refine(fits, verbose = FALSE), fits)
})

test_that("the functions of a sparsity path call its methods", {
  path <- normal_block(data, blocks = ex$parameters$C, sparsity = TRUE,
                       control = NB_control(verbose = FALSE, n_sparsity_penalties = 4, threshold = 1e-3))
  expect_equal(n_clusters(path), rep(3, 4))
  expect_equal(n_edges(path), path$criteria$n_edges)
  expect_length(clustering(path), 4)
  lambda <- path$sparsity[2]
  expect_identical(pick_model(path, sparsity = lambda), path$get_model(lambda))
  expect_error(pick_model(path), "`sparsity` is needed")
  set.seed(1)
  expect_identical(stability_selection(path, n_subsamples = 3), path)
  expect_false(anyNA(path$stability))
  expect_equal(best_model(path, "StARS", stability = 0)$sparsity, min(path$sparsity))
  expect_error(refine(path), "`refine\\(\\)` applies to a collection over a range")
})

test_that("the accessors of a sequential fit cover both stages", {
  set.seed(5)
  exm <- generate_normal_block_mean_data(n = 60, p = 12, d = 1, q = 3)
  dm  <- NormalBlockData$new(exm$Y, exm$X)
  fit <- normal_block_sequential(dm, blocks_mean = 3, blocks_var = 2)
  expect_identical(stage(fit, "mean"), fit$mean)
  expect_identical(stage(fit, "var"), fit$var)
  expect_equal(n_clusters(fit), c(mean = 3, var = 2))
  expect_named(clustering(fit), c("mean", "var"))
  expect_equal(cluster_sizes(fit)$var, fit$var$cluster_sizes)
  expect_equal(nobs(fit), 60)
  ## the fitted values of both stages and the residuals add up to Y
  expect_equal(fitted(fit) + residuals(fit), exm$Y, ignore_attr = TRUE)
  s <- summary(fit)
  expect_s3_class(s, "summary.normal_block_sequential")
  expect_output(print(s), "Variance-block stage")
  expect_s3_class(plot(fit), "ggplot")
  expect_output(print(fit), "stage\\(x, \"mean\"\\)")
  expect_error(stage(fit$mean), "applies to a sequential fit")
})

test_that("a cross-validation has a summary and its selected q", {
  set.seed(2)
  cv <- normal_block_cv(data, blocks = 2:3, folds = 3)
  expect_equal(n_clusters(cv), attr(cv, "best"))
  expect_equal(nobs(cv), 60)
  s <- summary(cv)
  expect_equal(s$best, attr(cv, "best"))
  expect_equal(s$n_folds, 3)
  expect_output(print(s), "one-standard-error rule")
})

test_that("the layer of zeros of a zero-inflated model has its accessors", {
  set.seed(3)
  Yz <- ex$Y
  Yz[sample(length(Yz), 150)] <- 0
  X0 <- cbind(1, rnorm(60))
  dz <- NormalBlockData$new(Yz, ex$X, X0 = X0)
  model <- normal_block(dz, blocks = 3, zero_inflation = TRUE, control = ctrl)
  kappa <- zero_probabilities(model)
  expect_equal(unname(kappa), unname(model$model_par$kappa))
  expect_equal(dim(kappa), c(60, 12))
  expect_equal(unname(coef(model, type = "zero")), unname(model$model_par$B0))
  expect_equal(dim(coef(model, type = "zero")), c(2, 12))
  ## at new observations, the same regressions
  expect_equal(zero_probabilities(model, X0 = X0[1:5, ]), kappa[1:5, ], ignore_attr = TRUE)
  expect_error(zero_probabilities(model, X0 = X0[, 1, drop = FALSE]), "2 column")
  ## shared by the models of a collection
  fits <- normal_block(dz, blocks = 2:3, zero_inflation = TRUE, control = ctrl)
  expect_equal(zero_probabilities(fits), kappa)
  ## an intercept only gives the proportions of zeros
  m1 <- normal_block(Yz, blocks = 3, zero_inflation = TRUE, control = ctrl)
  expect_equal(zero_probabilities(m1)[1, ], colMeans(Yz == 0), ignore_attr = TRUE)
  ## only for zero-inflated models
  plain <- normal_block(data, blocks = 3, control = ctrl)
  expect_error(zero_probabilities(plain), "applies to zero-inflated models")
  expect_error(coef(plain, type = "zero"), "applies to zero-inflated models")
  expect_error(zero_probabilities(ex$Y), "`zero_probabilities\\(\\)` applies to")
})

test_that("the functions explain which objects they apply to", {
  model <- normal_block(data, blocks = 3, control = ctrl)
  expect_error(n_clusters(ex$Y), "`n_clusters\\(\\)` applies to")
  expect_error(best_model(model), "`best_model\\(\\)` applies to a collection")
  expect_error(memberships(list()), "applies to a fitted model")
  expect_error(stability_selection(model), "applies to a collection along a sparsity path")
  mean_model <- normal_block(data, blocks = 3, model = "mean", control = ctrl)
  expect_error(within_block_correlations(mean_model), "applies to a variance-block model")
  expect_error(heldout_loglik(model, list(ex$Y)), "`newdata` must be a matrix of responses or a NormalBlockData")
  ## new responses given as a matrix, with their covariates
  expect_equal(heldout_loglik(model, ex$Y, X = ex$X), heldout_loglik(model, normal_block_data(ex$Y, ex$X)))
})

test_that("the printed objects point to the accessors, and NormalBlockData prints", {
  model <- normal_block(data, blocks = 3, control = ctrl)
  expect_output(print(model), "Accessors: n_clusters")
  fits <- normal_block(data, blocks = 2:3, control = ctrl)
  expect_output(print(fits), "best_model\\(\\), pick_model\\(\\)")
  expect_output(print(data), "n = 60 observations, p = 12 variables")
  expect_false(exists("get_model", envir = asNamespace("normalblockr"), inherits = FALSE) &&
                 "get_model" %in% getNamespaceExports("normalblockr"))
})
