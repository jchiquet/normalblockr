###############################################################################
## NormalBlockData (R/NormalBlockData.R) and normal_block_data(). With
## scale = TRUE each column of Y is divided by its own standard deviation
## (no centering -- the model's own intercept in X is expected to absorb the
## mean). The default, scale = NULL, defers to the model family: rescaled for
## variance-block models, unscaled for mean-block ones.
set.seed(1)
n <- 40; p <- 6
Y <- matrix(rnorm(n * p), n, p) * matrix(c(1, 10, 100, 0.1, 1000, 1), n, p, byrow = TRUE)
X <- matrix(1, n, 1)

test_that("scale = TRUE rescales each column to unit variance, without centering", {
  data <- NormalBlockData$new(Y, X, scale = TRUE)
  expect_equal(apply(data$Y, 2, sd), rep(1, p), tolerance = 1e-10)
  expect_equal(data$Y_scale, apply(Y, 2, sd))
  ## not centered: dividing by sd alone does not zero out the column means
  expect_false(isTRUE(all.equal(colMeans(data$Y), rep(0, p))))
  expect_equal(data$Y, Y / matrix(data$Y_scale, n, p, byrow = TRUE))
})

test_that("scale = FALSE leaves Y untouched", {
  data <- NormalBlockData$new(Y, X, scale = FALSE)
  expect_equal(data$Y, Y)
  expect_equal(data$Y_scale, rep(1, p))
})

test_that("scaling does not change which entries are zero (zeros/zeros_bar unaffected)", {
  Yz <- Y; Yz[1:5, 1] <- 0
  data_scaled   <- NormalBlockData$new(Yz, X, scale = TRUE)
  data_unscaled <- NormalBlockData$new(Yz, X, scale = FALSE)
  expect_equal(data_scaled$zeros_bar, data_unscaled$zeros_bar)
  expect_equal(data_scaled$nY, data_unscaled$nY)
})

test_that("constant columns of Y are refused, and named", {
  Yconst <- Y; Yconst[, c(1, 3)] <- 0
  expect_error(NormalBlockData$new(Yconst, X), "constant columns.*: 1, 3")
  colnames(Yconst) <- paste0("v", seq_len(ncol(Y)))
  expect_error(NormalBlockData$new(Yconst, X, scale = TRUE), "v1, v3")
  ## allowed for data only used to evaluate a fitted model
  expect_silent(NormalBlockData$new(Yconst, X, check_constant = FALSE))
})

test_that("scale = NULL (default) defers to the family: rescaled for var, unscaled for mean", {
  data <- NormalBlockData$new(Y, X)
  expect_null(data$scale)
  expect_equal(data$Y, Y)
  var_data <- data$for_family("var")
  expect_equal(var_data$Y, NormalBlockData$new(Y, X, scale = TRUE)$Y)
  expect_identical(data$for_family("var"), var_data)   # built once, shared
  expect_identical(data$for_family("mean"), data)
  ## by every model of a collection, hence one memoized OLS fit
  coll <- get_model(data, 2:3, control = NB_control(verbose = FALSE))
  for (m in coll$models) expect_identical(m$data, var_data)
  ## an explicit choice is kept by both families
  for (sc in c(TRUE, FALSE)) {
    d <- NormalBlockData$new(Y, X, scale = sc)
    expect_identical(d$for_family("var"), d)
    expect_identical(d$for_family("mean"), d)
  }
  expect_error(NormalBlockData$new(Y, X, scale = NA), "scale must be")
})

test_that("models fitted on default data use their family's scale, whatever the entry point", {
  C <- model.matrix(~ 0 + factor(rep(1:2, each = 3)))
  data <- NormalBlockData$new(Y, X)
  ctrl <- NB_control(verbose = FALSE)
  expect_equal(normal_block(data, blocks = C, control = ctrl)$data$Y_scale, apply(Y, 2, sd))
  expect_equal(normal_block(data, blocks = C, model = "mean", control = ctrl)$data$Y_scale, rep(1, p))
  expect_equal(NormalBlockVarKnownClusters$new(data, C)$data$Y_scale, apply(Y, 2, sd))
  expect_equal(NormalBlockMeanKnownClusters$new(data, C)$data$Y_scale, rep(1, p))
  ## a collection shares one data object across its models
  co <- normal_block(data, blocks = 1:2, control = ctrl)
  expect_identical(co$models[[1]]$data, co$models[[2]]$data)
})

test_that("a zero-inflated model is rescaled without its zeros, as its Gaussian part sees Y (#103)", {
  set.seed(2)
  L <- matrix(rnorm(n * p), n, p) + 2
  absent <- matrix(rbinom(n * p, 1, 0.3), n, p)
  Yz <- L; Yz[absent == 1] <- 0
  Yna <- L; Yna[absent == 1] <- NA
  sd_seen <- apply(Yna, 2, sd, na.rm = TRUE)
  dz <- NormalBlockData$new(Yz, X, zeros = absent)
  expect_equal(dz$for_family("var", TRUE)$Y_scale, sd_seen)
  expect_equal(dz$for_family("var", FALSE)$Y_scale, apply(Yz, 2, sd))
  expect_identical(dz$for_family("var", TRUE), dz$for_family("var", TRUE))   # built once
  ## the same scale as with the zeros coded as missing values
  expect_equal(NormalBlockData$new(Yna, X)$for_family("var")$Y_scale, sd_seen)
  ## the values standing for the zeros do not matter
  Yz2 <- Yz; Yz2[absent == 1] <- 10
  expect_equal(NormalBlockData$new(Yz2, X, zeros = absent)$for_family("var", TRUE)$Y_scale, sd_seen)
  ## an explicit scale = TRUE gets a copy for the zero-inflated models
  dt <- NormalBlockData$new(Yz, X, scale = TRUE, zeros = absent)
  expect_equal(dt$Y_scale, apply(Yz, 2, sd))
  expect_equal(dt$for_family("mean", TRUE)$Y_scale, sd_seen)
  expect_true(dt$for_family("var", TRUE)$subset(1:20)$zero_inflation)
  ## whatever the entry point
  C <- model.matrix(~ 0 + factor(rep(1:2, each = 3)))
  ctrl <- NB_control(verbose = FALSE)
  expect_equal(normal_block(dz, blocks = C, zero_inflation = TRUE, control = ctrl)$data$Y_scale, sd_seen)
  expect_equal(ZINormalBlockVarKnownClusters$new(dz, C)$data$Y_scale, sd_seen)
  ## without zeros, a zero-inflated model shares the copy of the others
  d <- NormalBlockData$new(Y, X)
  expect_identical(d$for_family("var", TRUE), d$for_family("var"))
})

test_that("subset() keeps X0, the zeros mask, the formula and the scale request; Y_original is Y as given", {
  Xf <- cbind(X1 = rnorm(n), X2 = rnorm(n))
  X0 <- cbind(Z1 = 1, Z2 = rnorm(n))
  zeros <- matrix(rbinom(n * p, 1, 0.2), n, p)
  d <- NormalBlockData$new(Y, Xf, X0 = X0, formula = ~ X1 | Z2, scale = TRUE, zeros = zeros)
  expect_equal(d$Y_original, Y)
  rows <- 3:30
  s <- d$subset(rows)
  expect_equal(s$Y_original, Y[rows, ])
  expect_true(isTRUE(s$scale))
  expect_equal(s$Y, NormalBlockData$new(Y[rows, ], Xf[rows, ], scale = TRUE)$Y)
  expect_equal(s$X, d$X[rows, ], ignore_attr = TRUE)
  expect_equal(s$X0, d$X0[rows, ], ignore_attr = TRUE)
  expect_equal(s$zeros, zeros[rows, ])
  expect_identical(s$formula, d$formula)
  expect_null(NormalBlockData$new(Y, X)$subset(rows)$scale)
})

test_that("an explicit zeros mask overrides the default Y == 0", {
  mask <- matrix(0, n, p); mask[1:5, 1:2] <- 1
  default  <- NormalBlockData$new(Y, X)
  explicit <- NormalBlockData$new(Y, X, zeros = mask)
  expect_equal(sum(default$zeros), 0)
  expect_equal(explicit$zeros, mask)
  expect_equal(explicit$zeros_bar, 1 - mask)
  expect_equal(explicit$npY, n * p - 10)
  expect_equal(explicit$nY, colSums(1 - mask))
  expect_error(NormalBlockData$new(Y, X, zeros = mask[, -1]), "same dimensions")
})

###############################################################################
## normal_block_data(), and the matrices passed directly to the fitting
## functions (R/normal_block_data.R).
set.seed(21)
ex <- generate_normal_block_var_data(n = 60, p = 12, d = 2, q = 3)
ctrl <- NB_control(verbose = FALSE)

test_that("normal_block_data() builds the data, with an intercept by default", {
  d <- normal_block_data(ex$Y, ex$X)
  expect_s3_class(d, "NormalBlockData")
  expect_equal(d$X, ex$X, ignore_attr = TRUE)
  d0 <- normal_block_data(ex$Y)
  expect_equal(dim(d0$X), c(60, 1))
  expect_equal(colnames(d0$X), "(Intercept)")
  expect_true(all(d0$X == 1))
  expect_equal(normal_block_data(as.data.frame(ex$Y))$Y, d0$Y, ignore_attr = TRUE)
})

test_that("the fitting functions take the matrices directly", {
  set.seed(1); direct <- normal_block(ex$Y, X = ex$X, blocks = 3, control = ctrl)
  set.seed(1); prepared <- normal_block(normal_block_data(ex$Y, ex$X), blocks = 3, control = ctrl)
  expect_equal(direct$loglik, prepared$loglik)
  expect_equal(clustering(direct), clustering(prepared))

  set.seed(1); no_x <- normal_block(ex$Y, blocks = 3, control = ctrl)
  set.seed(1); ref  <- normal_block(normal_block_data(ex$Y), blocks = 3, control = ctrl)
  expect_equal(no_x$loglik, ref$loglik)

  set.seed(1); cv <- normal_block_cv(ex$Y, X = ex$X, blocks = 2:3, folds = 3)
  expect_s3_class(cv, "normal_block_cv")
  seq <- normal_block_sequential(ex$Y, X = ex$X, blocks_mean = 2, blocks_var = 2)
  expect_s3_class(seq, "normal_block_sequential")
})

test_that("X goes with a matrix of responses, not with a NormalBlockData object", {
  d <- normal_block_data(ex$Y, ex$X)
  expect_error(normal_block(d, X = ex$X, blocks = 3, control = ctrl), "already holds its covariates")
  expect_error(normal_block("Y", blocks = 3), "matrix of responses or a NormalBlockData")
  expect_error(normal_block(ex$Y, X = ex$X[1:10, ], blocks = 3, control = ctrl), "same number of rows")
})
