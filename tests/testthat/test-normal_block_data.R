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
