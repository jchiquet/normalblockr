###############################################################################
## The R6 plumbing of the variance-block models: calling the Rcpp/Armadillo
## cores (NormalBlockVarKnownClusters_fit / NormalBlockVarUnknownClusters_fit,
## src/exports.cpp) directly from the R6 initialization
## (private$optim_initialize(), reached through `.__enclos_env__`) gives what
## the R6 object gets through optimize(), unpenalized (sparsity = 0) or
## penalized (in-package graphical lasso).
## Use pre-save testdata (seed are hard to handle in testhat)
testdata <- readRDS("testdata/testdata_normal.RDS")
Y <- testdata$Y
X <- testdata$X
C <- testdata$parameters$C ; q <- ncol(C)

niter     <- 6
threshold <- -1 # never trigger early stopping: forces exactly `niter` iterations

test_that("NormalBlockVarKnownClusters_fit matches NormalBlockVarKnownClusters (diagonal/spherical, unpenalized/sparse)", {
  data <- NormalBlockData$new(Y, X, scale = TRUE)

  for (nc in c("diagonal", "spherical")) {
    for (sparsity in c(0, 0.05)) {
      model <- NormalBlockVarKnownClusters$new(data, C, sparsity = sparsity,
                                    control = NB_control(noise_covariance = nc, verbose = FALSE))
      init <- model$.__enclos_env__$private$optim_initialize()
      model$optimize(control = list(niter = niter, threshold = threshold))

      res <- NormalBlockVarKnownClusters_fit(Y = data$Y, X = data$X, C = C,
                                    B0 = init$B, dm1_0 = init$dm1, Omega0 = init$Omega,
                                    sparsity = sparsity, sparsity_weights = model$sparsity_weights,
                                    noise_covariance = nc, niter = niter, threshold = threshold)

      expect_equal(res$B,      model$model_par$B,      tolerance = 1e-8)
      expect_equal(res$dm1,    model$model_par$dm1,    tolerance = 1e-8)
      expect_equal(res$Omega, model$model_par$Omega, tolerance = 1e-8)
      expect_equal(res$gamma,  model$posterior_par$gamma, tolerance = 1e-8)
      expect_equal(res$mu,     model$posterior_par$mu,    tolerance = 1e-8)
      expect_equal(res$objective[-1], model$objective, tolerance = 1e-8)
    }
  }
})

test_that("NormalBlockVarUnknownClusters_fit matches NormalBlockVarUnknownClusters (diagonal/spherical, unpenalized/sparse)", {
  data <- NormalBlockData$new(Y, X, scale = TRUE)

  for (nc in c("diagonal", "spherical")) {
    for (sparsity in c(0, 0.05)) {
      model <- NormalBlockVarUnknownClusters$new(data, q, sparsity = sparsity,
                              control = NB_control(noise_covariance = nc, verbose = FALSE))
      init <- model$.__enclos_env__$private$optim_initialize()
      model$optimize(control = list(niter = niter, threshold = threshold))

      res <- NormalBlockVarUnknownClusters_fit(Y = data$Y, X = data$X,
                                      B0 = init$B, dm1_0 = init$dm1, Omega0 = init$Omega,
                                      C0 = init$C, alpha0 = init$alpha, M0 = init$M, S0 = init$S,
                                      sparsity = sparsity, sparsity_weights = model$sparsity_weights,
                                      noise_covariance = nc, fixed_tau = FALSE,
                                      niter = niter, threshold = threshold)

      expect_equal(res$B,      model$model_par$B,      tolerance = 1e-8)
      expect_equal(res$dm1,    model$model_par$dm1,    tolerance = 1e-8)
      expect_equal(res$Omega, model$model_par$Omega, tolerance = 1e-8)
      expect_equal(res$C,      model$var_par$tau,      tolerance = 1e-8)
      expect_equal(res$alpha,  model$model_par$alpha,  tolerance = 1e-8)
      expect_equal(res$M,      model$var_par$M,        tolerance = 1e-8)
      expect_equal(res$S,      model$var_par$S,        tolerance = 1e-8)
      expect_equal(res$objective[-1], model$objective, tolerance = 1e-8)
    }
  }
})

###############################################################################
## The same for the zero-inflated variance-block models
## (ZINormalBlockVar{Known,Unknown}Clusters_fit).
testdata <- readRDS("testdata/testdata_normal_zi.RDS")
Y <- testdata$Y
X <- testdata$X
C <- testdata$parameters$C ; q <- ncol(C)

niter     <- 5
threshold <- -1 # never trigger early stopping: forces exactly `niter` iterations

## a zero-inflated model is fitted on its own rescaled copy of the data, whose
## standard deviations leave the zeros out (see NormalBlockData$for_family())
test_that("ZINormalBlockVarKnownClusters_fit matches ZINormalBlockVarKnownClusters (diagonal/spherical, unpenalized/sparse)", {
  data <- NormalBlockData$new(Y, X, scale = TRUE)

  for (nc in c("diagonal", "spherical")) {
    for (sparsity in c(0, 0.05)) {
      model <- ZINormalBlockVarKnownClusters$new(data, C, sparsity = sparsity,
                                      control = NB_control(noise_covariance = nc, verbose = FALSE))
      init <- model$.__enclos_env__$private$optim_initialize()
      model$optimize(control = list(niter = niter, threshold = threshold))

      zi_cond_mean <- model$.__enclos_env__$private$ZI_cond_mean

      res <- ZINormalBlockVarKnownClusters_fit(Y = model$data$Y, X = model$data$X,
                                    zeros_bar = model$data$zeros_bar, zi_cond_mean = zi_cond_mean, C = C,
                                    B0 = init$B, dm1_0 = init$dm1, Omega0 = init$Omega,
                                    sparsity = sparsity, sparsity_weights = model$sparsity_weights,
                                    noise_covariance = nc, niter = niter, threshold = threshold)

      gamma_r <- model$posterior_par$gamma
      gamma_cpp <- lapply(seq_len(data$n), function(i) res$gamma[, , i])

      expect_equal(res$B,      model$model_par$B,      tolerance = 1e-8)
      expect_equal(res$dm1,    model$model_par$dm1,    tolerance = 1e-8)
      expect_equal(res$Omega, model$model_par$Omega, tolerance = 1e-8)
      expect_equal(res$mu,     model$posterior_par$mu, tolerance = 1e-8)
      expect_equal(gamma_cpp,  gamma_r,                tolerance = 1e-8)
      expect_equal(res$objective[-1], model$objective, tolerance = 1e-8)
    }
  }
})

test_that("ZINormalBlockVarUnknownClusters_fit matches ZINormalBlockVarUnknownClusters (diagonal/spherical, unpenalized/sparse)", {
  data <- NormalBlockData$new(Y, X, scale = TRUE)

  for (nc in c("diagonal", "spherical")) {
    for (sparsity in c(0, 0.05)) {
      model <- ZINormalBlockVarUnknownClusters$new(data, q, sparsity = sparsity,
                                 control = NB_control(noise_covariance = nc, verbose = FALSE))
      init <- model$.__enclos_env__$private$optim_initialize()
      model$optimize(control = list(niter = niter, threshold = threshold))

      zi_cond_mean <- model$.__enclos_env__$private$ZI_cond_mean

      res <- ZINormalBlockVarUnknownClusters_fit(Y = model$data$Y, X = model$data$X,
                                      zeros_bar = model$data$zeros_bar, zi_cond_mean = zi_cond_mean,
                                      B0 = init$B, dm1_0 = init$dm1, Omega0 = init$Omega,
                                      C0 = init$C, alpha0 = init$alpha, M0 = init$M, S0 = init$S,
                                      sparsity = sparsity, sparsity_weights = model$sparsity_weights,
                                      noise_covariance = nc, fixed_tau = FALSE,
                                      niter = niter, threshold = threshold)

      expect_equal(res$B,      model$model_par$B,      tolerance = 1e-8)
      expect_equal(res$dm1,    model$model_par$dm1,    tolerance = 1e-8)
      expect_equal(res$Omega, model$model_par$Omega, tolerance = 1e-8)
      expect_equal(res$C,      model$var_par$tau,      tolerance = 1e-8)
      expect_equal(res$alpha,  model$model_par$alpha,  tolerance = 1e-8)
      expect_equal(res$M,      model$var_par$M,        tolerance = 1e-8)
      expect_equal(res$S,      model$var_par$S,        tolerance = 1e-8)
      expect_equal(res$objective[-1], model$objective, tolerance = 1e-8)
    }
  }
})
