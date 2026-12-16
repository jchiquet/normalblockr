###############################################################################
## The clustering-heuristic registry (private$clustering_methods, in
## R/NormalBlockBase.R): the user-selectable algorithms (kmeans/sbm, via
## NB_control(clustering_init = )), the ward2
## fallback used whenever the chosen one collapses to fewer than q clusters,
## and how comparable the optima they lead to are on well-separated data.
##
## How a collection reuses the q-independent part of these is a separate
## concern, in test-shared-initialization.R.
###############################################################################
set.seed(123)
ex   <- generate_normal_block_var_data(n = 30, p = 10, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)

test_that("every user-selectable clustering heuristic name produces a valid q-cluster init", {
  for (approx in c("kmeans", "sbm")) {
    model <- NormalBlockVarUnknownClusters$new(data, 3, control = NB_control(verbose = FALSE, clustering_init = approx))
    expect_no_error(model$optimize(control = list(niter = 2, threshold = -1)))
    expect_equal(model$q, 3)
  }
})

test_that("heuristic_clustering() falls back to ward2 when the chosen method collapses clusters", {
  model <- NormalBlockVarUnknownClusters$new(data, 3, control = NB_control(verbose = FALSE, clustering_init = "kmeans"))
  priv  <- model$.__enclos_env__$private

  ## Force the chosen heuristic to always return a single cluster, regardless of R
  priv$clustering_methods$kmeans <- function(R, q) rep(1, ncol(R))

  R <- matrix(rnorm(data$n * data$p), data$n, data$p)
  C <- suppressWarnings(priv$heuristic_clustering(R))

  expect_equal(dim(C), c(data$p, 3))
  expect_equal(length(unique(get_clusters(C))), 3)
})

test_that("the ward2 fallback does not error on a (near-)constant column (cor() = NA, e.g. a rare ZI variable)", {
  R <- matrix(rnorm(data$n * data$p), data$n, data$p)
  R[, 1] <- 0; R[1, 1] <- 5 # a single non-zero residual for variable 1
  expect_no_warning(cl <- cutree(normalblockr:::ward2_tree(R), 3))
  expect_length(cl, data$p)
  expect_equal(length(unique(cl)), 3)
})

test_that("kmeans falls back when there are fewer distinct columns than clusters", {
  ## e.g. zero-inflated variables whose residuals are all zero
  R <- matrix(rnorm(data$n * 2), data$n, 2)[, c(1, 1, 2, 2, 2)]
  expect_equal(normalblockr:::kmeans_columns(R, 3), rep(1L, 5))
  priv <- NormalBlockVarUnknownClusters$new(data, 3, control = NB_control(verbose = FALSE))$.__enclos_env__$private
  expect_no_error(C <- suppressWarnings(priv$heuristic_clustering(R)))
  expect_equal(ncol(C), 3)
})

test_that("the former heuristics are replaced by kmeans, with a warning", {
  for (init in c("ward2", "spectral", "best_of_inits"))
    expect_warning(ctrl <- NB_control(clustering_init = init), "no longer available")
  expect_equal(ctrl$clustering_init, "kmeans")
  expect_error(NB_control(clustering_init = "hclust"), "must name a known heuristic")
})

test_that("the heuristics reach comparable optima on a variance-block model", {
  td   <- readRDS("testdata/testdata_normal.RDS")
  q    <- ncol(td$parameters$C)
  data <- NormalBlockData$new(td$Y, td$X)

  set.seed(1)
  model_kmeans <- NormalBlockVarUnknownClusters$new(data, q, control = NB_control(clustering_init = "kmeans"))
  model_kmeans$optimize()

  model_sbm <- NormalBlockVarUnknownClusters$new(data, q, control = NB_control(clustering_init = "sbm"))
  model_sbm$optimize()

  expect_gt(model_kmeans$loglik, -2650)
  expect_gt(model_sbm$loglik, -2650)

  expect_gt(aricode::ARI(model_kmeans$clustering, model_sbm$clustering), 0.75)
})
