# Methods for a Sequential Mean-then-Variance Fit

The usual methods for a fit of
[`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md).
Each stage, extracted by
[`stage()`](https://jchiquet.github.io/normalblockr/reference/stage.md),
is a model
([normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).

## Usage

``` r
# S3 method for class 'normal_block_sequential'
nobs(object, ...)

# S3 method for class 'normal_block_sequential'
print(x, ...)

# S3 method for class 'normal_block_sequential'
fitted(object, ...)

# S3 method for class 'normal_block_sequential'
residuals(object, ...)

# S3 method for class 'normal_block_sequential'
summary(object, ...)

# S3 method for class 'summary.normal_block_sequential'
print(x, ...)

# S3 method for class 'normal_block_sequential'
plot(x, ...)
```

## Arguments

- object, x:

  a fit of
  [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md);
  for `print.summary.normal_block_sequential()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  not used, only here for S3 compatibility

## Value

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): an n x p
  matrix.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): a number.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.normal_block_sequential`.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x` or the
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object, invisibly.

## Details

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html): the sum of
  the fitted values of the two stages.
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) returns
  `Y - fitted(object)`; those of the first stage alone are
  `residuals(stage(object, "mean"))`.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of
  observations n.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): both stages and,
  when aricode is available, the adjusted Rand index between their
  partitions.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the number
  of variables in each pair of a mean-block cluster and a variance-block
  cluster.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
fit
#> A sequential mean-then-variance normal-block fit
#> ===========================================================================
#>   mean-block stage    : 3 clusters -- diagonal normal-block-mean model with 3
#>                         unknown clusters
#>   variance-block stage: 2 clusters -- diagonal normal-block-var model with 2
#>                         unknown clusters
#>   ARI between the two partitions: 0.212 
#>   (near 0 means the two structures are unrelated, as is usual)
#> ===========================================================================
#> * Each stage: stage(x, "mean"), stage(x, "var")
#> * Both stages: n_clusters(), clustering(), cluster_sizes(), summary(), plot()
#> * Whole fit: fitted(), residuals()
summary(fit)
#> Mean-block stage
#> A diagonal normal-block-mean model with 3 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        25 3       0        0 -3598.931 7197.862 7313.627 7324.935 7313.627
#>  niter
#>     13
#> ==========================================================================
#> * Cluster sizes: 0, 5, 15
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2188.703 4377.407 4568.829 4568.831 4570.216
#>  niter
#>     15
#> ==========================================================================
#> * Cluster sizes: 12, 8
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: 0.212 
head(fitted(fit)[, 1:5])
#>          [,1]     [,2]     [,3]     [,4]     [,5]
#> [1,] 4.732146 6.144918 6.031051 6.483936 4.558748
#> [2,] 6.439058 9.326133 9.259541 9.043457 6.944582
#> [3,] 5.781892 2.887602 2.429770 6.857645 1.674079
#> [4,] 1.361932 3.746721 3.792814 2.366700 3.052507
#> [5,] 4.393807 9.228920 9.359636 6.852269 7.168741
#> [6,] 6.122284 3.775394 3.341381 7.432873 2.355783
head(residuals(fit)[, 1:5])
#>           [,1]        [,2]       [,3]       [,4]        [,5]
#> [1,] 0.6566314  0.67018867 -0.5080338 -3.5280771 -1.91040444
#> [2,] 0.5834975 -1.04170007  2.9793979  1.1981778  0.23898460
#> [3,] 0.9114131  0.70000643  0.2215302  0.5693067  1.28356743
#> [4,] 0.6018396 -0.78584974  0.6720955  0.2862734  1.30899667
#> [5,] 2.0377567 -0.91646382  1.5496824  1.2898926  1.23509059
#> [6,] 1.7006116  0.05468537  0.7293547 -1.3523581 -0.05795454
nobs(fit)
#> [1] 80
plot(fit)
```
