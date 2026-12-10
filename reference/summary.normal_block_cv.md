# Summarize a Cross-Validated Log-Likelihood

The selected numbers of clusters and the table of held-out
log-likelihoods.

## Usage

``` r
# S3 method for class 'normal_block_cv'
summary(object, ...)

# S3 method for class 'summary.normal_block_cv'
print(x, ...)
```

## Arguments

- object:

  an object of class `normal_block_cv`, from
  [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)

- ...:

  not used, only here for S3 compatibility

- x:

  an object of class `summary.normal_block_cv`

## Value

[`summary()`](https://rdrr.io/r/base/summary.html): an object of class
`summary.normal_block_cv`, a list with the q selected by the
one-standard-error rule (`best`), the q maximizing the held-out
log-likelihood (`best_max`), the number of observations and of folds,
and the `table` of held-out log-likelihoods.
[`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 60, p = 15, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
set.seed(1)
cv <- normal_block_cv(data, blocks = 2:4, folds = 3)
summary(cv)
#> Cross-validated log-likelihood over 60 observations, 3 folds
#>   q selected (one-standard-error rule): 3 
#>   q maximizing the held-out log-likelihood: 4 
#>  q    loglik       se
#>  2 -1704.196 36.89820
#>  3 -1610.925 28.13114
#>  4 -1604.774 28.12861
```
