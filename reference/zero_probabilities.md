# Probabilities of Zero of a Zero-Inflated Model

The probabilities \\\kappa\_{ij}\\ that the entries of Y are zeros, in a
zero-inflated model. They are estimated before the (V)EM algorithm, by
one logistic regression per variable on the zero-inflation design `X0`
of
[`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md),
and do not depend on the latent variables: the Gaussian part of the
model is fitted on the non-zero entries, as if the zeros were missing.
With an intercept only (the default `X0`), the probability of zero of a
variable is its proportion of zeros. The coefficients of the regressions
are given by `coef(x, type = "zero")`.

## Usage

``` r
zero_probabilities(x, ...)

# S3 method for class 'NormalBlockBase'
zero_probabilities(x, X0 = NULL, ...)

# S3 method for class 'NormalBlockCollection'
zero_probabilities(x, X0 = NULL, ...)
```

## Arguments

- x:

  a zero-inflated model, or a collection of zero-inflated models, fitted
  by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md).

- ...:

  not used, only here for S3 compatibility

- X0:

  an optional zero-inflation design matrix with the columns of the one
  used to fit the model, for the probabilities at new observations.

## Value

an n x p matrix of probabilities, named after the rows and the columns
of Y (the rows of `X0` when given). The models of a collection share it,
being fitted on the same data.

## See also

[coef()](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
with `type = "zero"`, and
[`vignette("zero-inflated-normal-block")`](https://jchiquet.github.io/normalblockr/articles/zero-inflated-normal-block.md).

## Examples

``` r
ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
Y <- ex$Y
Y[sample(length(Y), 200)] <- 0
model <- normal_block(Y, blocks = 3, zero_inflation = TRUE,
                      control = NB_control(verbose = FALSE))
zero_probabilities(model)[1:3, 1:5]
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] 0.04 0.22 0.22 0.34 0.24
#> [2,] 0.04 0.22 0.22 0.34 0.24
#> [3,] 0.04 0.22 0.22 0.34 0.24
coef(model, type = "zero")[, 1:5]
#> [1] -3.1780538 -1.2656664 -1.2656664 -0.6632942 -1.1526795
```
