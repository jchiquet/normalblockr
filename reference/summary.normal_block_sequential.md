# Summarize a Sequential Fit

The summaries of the two stages
([`summary.NormalBlockBase()`](https://jchiquet.github.io/normalblockr/reference/summary.NormalBlockBase.md))
and, when aricode is available, the adjusted Rand index between their
partitions.

## Usage

``` r
# S3 method for class 'normal_block_sequential'
summary(object, ...)

# S3 method for class 'summary.normal_block_sequential'
print(x, ...)
```

## Arguments

- object:

  an object of class `normal_block_sequential`

- ...:

  not used, only here for S3 compatibility

- x:

  an object of class `summary.normal_block_sequential`

## Value

[`summary()`](https://rdrr.io/r/base/summary.html): an object of class
`summary.normal_block_sequential`, a list with the summaries of the
`mean` and `var` stages and their `ARI`.
[`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
summary(fit)
#> Mean-block stage
#> A diagonal normal-block-mean model with 3 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity    loglik deviance     BIC      ICL    EBIC niter
#>        25 3       0        0 -3195.833 6391.665 6507.43 6520.552 6507.43    15
#> ===========================================================================
#> * Cluster sizes: 11, 8, 1
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL    EBIC niter
#>        44 2       1        0 -2129.725 4259.451 4450.873 4450.873 4452.26     9
#> ===========================================================================
#> * Cluster sizes: 11, 9
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: -0.037 
```
