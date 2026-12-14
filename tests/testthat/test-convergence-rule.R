###############################################################################
## Stopping rule of the (V)EM (NB_control()'s `threshold` and `convergence`):
## relative to the objective by default, with a looser default threshold for
## a penalized network; the C++ cores and the R reference loops share it.

test_that("the default rule is relative, its threshold resolved at fit time", {
  ctrl <- NB_control()
  expect_null(ctrl$threshold)
  expect_identical(ctrl$convergence, "relative")
  expect_error(NB_control(threshold = "a"), "threshold")
  expect_error(NB_control(convergence = "both"))

  expect_identical(convergence_threshold(ctrl, penalized = FALSE), 1e-8)
  expect_identical(convergence_threshold(ctrl, penalized = TRUE), 1e-7)
  expect_identical(convergence_threshold(NB_control(convergence = "absolute"), TRUE), 1e-4)
  expect_identical(convergence_threshold(NB_control(threshold = 1e-5), TRUE), 1e-5)
  ## internal control lists without `convergence` keep the absolute rule
  expect_identical(convergence_threshold(list(threshold = 1e-4), FALSE), 1e-4)

  set.seed(1)
  ex <- generate_normal_block_var_data(n = 50, p = 12, d = 1, q = 3)
  d  <- NormalBlockData$new(ex$Y, ex$X)
  threshold_of <- function(m) m$.__enclos_env__$private$threshold
  quiet <- NB_control(verbose = FALSE)
  expect_identical(threshold_of(normal_block(d, ex$parameters$C, control = quiet)), 1e-8)
  ## small penalized fits still converge slowly, possibly up to the cap
  expect_identical(threshold_of(suppressWarnings(
    normal_block(d, ex$parameters$C, sparsity = 0.05, control = quiet))), 1e-7)
})

test_that("the increments compared with the threshold are relative to the objective", {
  expect_equal(objective_increments(c(-1000, -999), relative = FALSE), 1)
  expect_equal(objective_increments(c(-1000, -999), relative = TRUE), 1e-3)
  ## an objective near 0 is not divided by its own small value
  expect_equal(objective_increments(c(-0.5, -0.4), relative = TRUE), 0.1)
  expect_true(has_converged(-1e6, -1e6 + 1e-3, 1e-8, relative = TRUE))
  expect_false(has_converged(-1e6, -1e6 + 1e-3, 1e-8, relative = FALSE))
})

test_that("a stricter rule needs more iterations, and both rules reach the same fit", {
  set.seed(2)
  ex <- generate_normal_block_var_data(n = 60, p = 20, d = 1, q = 3)
  d  <- NormalBlockData$new(ex$Y, ex$X)
  fit <- function(...) normal_block(d, ex$parameters$C, sparsity = 0.05,
                                    control = NB_control(verbose = FALSE, niter = 5000, ...))
  loose  <- fit(threshold = 1e-5)
  strict <- fit(threshold = 1e-9)
  niter <- function(m) m$.__enclos_env__$private$niter
  expect_lt(niter(loose), niter(strict))
  expect_equal(loose$loglik, strict$loglik, tolerance = 1e-4)
})

test_that("the warning at the iteration cap and plot_loglik() follow the rule", {
  set.seed(3)
  ex <- generate_normal_block_var_data(n = 50, p = 12, d = 1, q = 3)
  d  <- NormalBlockData$new(ex$Y, ex$X)
  expect_warning(m <- normal_block(d, 3, control = NB_control(verbose = FALSE, niter = 2, refine = FALSE,
                                                              threshold = 1e-12)),
                 "last relative increment")
  expect_true("log10(|relative increment|)" %in% levels(m$plot_loglik()$data$facet))
  expect_warning(m <- normal_block(d, 3, control = NB_control(verbose = FALSE, niter = 2, refine = FALSE,
                                                              threshold = 1e-12, convergence = "absolute")),
                 "last increment")
  expect_true("log10(|increment|)" %in% levels(m$plot_loglik()$data$facet))
})
