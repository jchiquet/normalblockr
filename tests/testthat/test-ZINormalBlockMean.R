###############################################################################
## Zero-inflated mean-block models (ZINormalBlockMean{Known,Unknown}Clusters):
## Sigma is diagonal or spherical only. Known clustering on data simulated
## here, unknown clustering on a frozen fixture (data simulated on the fly
## differ across BLAS/LAPACK builds, which made the ARI check fail on some
## platforms only).
set.seed(1234)
ex  <- generate_normal_block_mean_data(n = 100, p = 20, d = 2, q = 3)
Yzi <- ex$Y; Yzi[runif(length(Yzi)) < 0.25] <- 0
td  <- readRDS("testdata/testdata_normal_mean_block_zi.RDS")
cases <- list(
  known   = list(data0  = NormalBlockData$new(ex$Y, ex$X),
                 datazi = NormalBlockData$new(Yzi, ex$X),
                 blocks = ex$parameters$C),
  unknown = list(data0  = NormalBlockData$new(td$Y, td$X),
                 datazi = NormalBlockData$new(td$Yzi, td$X),
                 blocks = 3)
)
truth <- apply(td$C, 1, which.max)
ctrl  <- NB_control(verbose = FALSE)
fits  <- lapply(cases, function(cs) {
  set.seed(1) # the kmeans initialization draws random starts
  normal_block(cs$datazi, cs$blocks, model = "mean", zero_inflation = TRUE, control = ctrl)
})

test_that("with no zeros at all, the ZI model reduces to the plain diagonal one", {
  for (cs in cases) {
    set.seed(1)
    zi  <- normal_block(cs$data0, cs$blocks, model = "mean", zero_inflation = TRUE, control = ctrl)
    set.seed(1)
    ref <- normal_block(cs$data0, cs$blocks, model = "mean", control = ctrl)
    expect_equal(zi$loglik, ref$loglik, tolerance = 1e-5)
    expect_equal(aricode::ARI(zi$clustering, ref$clustering), 1)
    if (is.matrix(cs$blocks)) expect_equal(zi$model_par$B, ref$model_par$B, tolerance = 1e-4)
  }
})

test_that("the (V)EM never decreases its objective, and fitted values vanish on the masked entries", {
  for (k in names(cases)) {
    fit <- fits[[k]]
    expect_true(all(diff(fit$objective) > -1e-8))
    expect_equal(dim(fit$model_par$B), c(2L, 3L))
    expect_true(all(fit$fitted[cases[[k]]$datazi$zeros == 1] == 0))
  }
})

test_that("an unknown clustering is recovered, and nb_param counts alpha and kappa", {
  fit <- fits$unknown
  expect_gt(aricode::ARI(fit$clustering, truth), 0.8)
  ## q*d coefficients + p variances + (q-1) alpha + p*d0 zero-inflation
  expect_equal(fit$nb_param, 3L * 2L + 20L + 2L + 20L * 1L)
})

test_that("a spherical Sigma fits; a full Sigma and a penalty are refused", {
  cs <- cases$known
  fit <- normal_block(cs$datazi, cs$blocks, model = "mean", zero_inflation = TRUE,
                      control = NB_control(verbose = FALSE, noise_covariance = "spherical"))
  expect_true(all(diff(fit$objective) > -1e-8))
  expect_error(normal_block(cs$datazi, cs$blocks, model = "mean", zero_inflation = TRUE,
                            control = NB_control(verbose = FALSE, noise_covariance = "full")),
               "diagonal")
  expect_error(normal_block(cs$datazi, cs$blocks, sparsity = 0.1, model = "mean",
                            zero_inflation = TRUE, control = ctrl), "sparsity")
  expect_error(normal_block(cases$unknown$datazi, 3, sparsity = TRUE, model = "mean",
                            zero_inflation = TRUE, control = ctrl), "full Sigma")
})

test_that("a collection over a range of q runs, selects and refines", {
  ## a tight threshold, so that the deviances of these nested models are
  ## compared at convergence rather than where the optimizer stopped
  set.seed(1)
  coll <- normal_block(cases$unknown$datazi, 2:5, model = "mean", zero_inflation = TRUE,
                       control = NB_control(verbose = FALSE, threshold = 1e-8, niter = 1000))
  expect_s3_class(coll, "NormalBlockMeanCollectionClusters")
  expect_true(all(vapply(coll$models, inherits, logical(1), "ZINormalBlockMeanUnknownClusters")))
  expect_equal(nrow(coll$criteria), 4L)
  expect_true(all(is.finite(coll$criteria$BIC)))
  expect_equal(coll$get_best_model("ICL")$q, 3L)
  expect_true(all(diff(coll$criteria$deviance) <= 1e-6))
  coll$refine(verbose = FALSE)
  expect_true(all(is.finite(coll$criteria$BIC)))
})
