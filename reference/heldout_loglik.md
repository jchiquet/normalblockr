# Held-Out Log-Likelihood of a Normal-Block Model

The log-likelihood of new observations at the fitted parameters and, for
an estimated clustering, at the most probable partition. It is exact,
and given on Y's original scale.
[`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
uses it to select the number of clusters by cross-validation.

## Usage

``` r
heldout_loglik(x, newdata, per_observation = FALSE, X = NULL, ...)
```

## Arguments

- x:

  a model fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md).

- newdata:

  the new responses, a numeric matrix with the same variables as the
  training data and their covariates in `X`; or a
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
  object holding both (and zero-inflation covariates).

- per_observation:

  whether to return one value per observation rather than their sum.

- X:

  the covariates of the new observations, when `newdata` is a matrix;
  `NULL` for an intercept only.

- ...:

  not used, only here for S3 compatibility

## Value

the held-out log-likelihood, or a vector of `newdata$n` values.

## Examples

``` r
ex    <- generate_normal_block_var_data(n = 80, p = 20, d = 1, q = 3)
train <- normal_block_data(ex$Y[1:60, ], ex$X[1:60, , drop = FALSE])
test  <- normal_block_data(ex$Y[61:80, ], ex$X[61:80, , drop = FALSE])
model <- normal_block(train, blocks = 3, control = NB_control(verbose = FALSE))
heldout_loglik(model, test)
#> [1] -697.4002
```
