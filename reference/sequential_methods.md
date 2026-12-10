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

- ...:

  not used, only here for S3 compatibility

- object, x:

  a fit of
  [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md);
  for `print.summary.normal_block_sequential()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): an n x p
  matrix.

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
#>   ARI between the two partitions: 0.26 
#>   (near 0 means the two structures are unrelated, as is usual)
#> ===========================================================================
#> * Each stage: stage(x, "mean"), stage(x, "var")
#> * Both stages: n_clusters(), clustering(), cluster_sizes(), summary(), plot()
#> * Whole fit: fitted(), residuals()
summary(fit)
#> Mean-block stage
#> A diagonal normal-block-mean model with 3 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        25 3       0        0 -2359.682 4719.363 4835.128 4835.128 4835.128
#>  niter
#>      3
#> ===========================================================================
#> * Cluster sizes: 9, 6, 5
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2156.839 4313.679 4505.102 4505.236 4506.488
#>  niter
#>     19
#> ===========================================================================
#> * Cluster sizes: 10, 10
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: 0.26 
head(fitted(fit)[, 1:5])
#>            [,1]     [,2]       [,3]     [,4]     [,5]
#> [1,]  0.9190092 1.764924  1.0371457 3.148625 3.153778
#> [2,] -0.3721649 1.464475 -0.1281293 2.363508 2.230422
#> [3,] -1.0271173 1.025402 -0.7228571 1.445076 1.230666
#> [4,]  0.9647102 2.552955  1.0860690 4.506797 4.504910
#> [5,]  0.6560171 1.702311  0.7999004 2.990580 2.969863
#> [6,] -0.6899903 3.053176 -0.3987656 5.007398 4.810435
head(residuals(fit)[, 1:5])
#>             [,1]       [,2]        [,3]       [,4]       [,5]
#> [1,]  1.37986517  1.7263544  0.06054854  0.2474587 -0.8171508
#> [2,]  0.02966594 -1.0980555 -1.06228198  0.6360176 -0.4209669
#> [3,]  0.12489984 -0.4574031 -0.83736034  0.3874214 -0.2347667
#> [4,]  0.44699352  0.5913622  1.32258739 -0.1448107  1.7037442
#> [5,] -1.31698662  0.1747333  1.46092739 -0.3627013  1.1763776
#> [6,] -0.46372895 -0.3150338 -0.53576540  1.0091665  1.0285245
plot(fit)
```
