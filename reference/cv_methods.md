# Methods for a Cross-Validated Log-Likelihood

The usual methods for the output of
[`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md).

## Usage

``` r
# S3 method for class 'normal_block_cv'
nobs(object, ...)

# S3 method for class 'normal_block_cv'
summary(object, ...)

# S3 method for class 'summary.normal_block_cv'
print(x, ...)

# S3 method for class 'normal_block_cv'
print(x, ...)

# S3 method for class 'normal_block_cv'
plot(x, ...)
```

## Arguments

- object, x:

  the output of
  [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md);
  for `print.summary.normal_block_cv()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  not used, only here for S3 compatibility

## Value

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.normal_block_cv`, a list with the q selected by the
  one-standard-error rule (`best`), the q maximizing the held-out
  log-likelihood (`best_max`), and the `table` of held-out
  log-likelihoods.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): a number.

- [`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): a
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object.

## Details

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): the held-out
  log-likelihood of each number of clusters q, and the q selected.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the held-out
  log-likelihood against q, with one standard error on either side.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of
  observations n, split into the folds.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 60, p = 15, d = 1, q = 3)
data <- normal_block_data(ex$Y, ex$X)
set.seed(1)
cv <- normal_block_cv(data, blocks = 2:4, folds = 3)
#> Warning: diagonal normal-block-var model with 4 unknown clusters: (V)EM stopped at the niter cap (500) without reaching the convergence threshold (last relative increment = 2.62e-06, threshold = 1.0e-08). Consider raising `niter` in NB_control(), especially with many clusters -- see plot_loglik() to check.
cv
#> Cross-validated log-likelihood, 3 folds (larger is better)
#>  q    loglik       se
#>  2 -1765.945 41.02493
#>  3 -1659.648 34.15267
#>  4 -1640.453 33.19580
#> Best: q = 3 (one-standard-error rule; maximum at q = 4)
summary(cv)
#> Cross-validated log-likelihood over 60 observations, 3 folds
#>   q selected (one-standard-error rule): 3 
#>   q maximizing the held-out log-likelihood: 4 
#>  q    loglik       se
#>  2 -1765.945 41.02493
#>  3 -1659.648 34.15267
#>  4 -1640.453 33.19580
nobs(cv)
#> [1] 60
plot(cv)
```
