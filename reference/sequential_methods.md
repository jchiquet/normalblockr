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
data <- normal_block_data(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
fit
#> A sequential mean-then-variance normal-block fit
#> ===========================================================================
#>   mean-block stage    : 3 clusters -- diagonal normal-block-mean model with 3
#>                         unknown clusters
#>   variance-block stage: 2 clusters -- diagonal normal-block-var model with 2
#>                         unknown clusters
#>   ARI between the two partitions: 0.06 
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
#>        25 3       0        0 -2998.053 5996.106 6111.871 6111.949 6111.871
#>  niter
#>      3
#> ==========================================================================
#> * Cluster sizes: 5, 6, 9
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ===============================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        44 2       1        0 -2182.21 4364.419 4555.842 4555.842 4557.228    19
#> ===============================================================================
#> * Cluster sizes: 12, 8
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: 0.06 
head(fitted(fit)[, 1:5])
#>            [,1]        [,2]        [,3]       [,4]       [,5]
#> [1,]  4.9385966  5.11403038  4.33976911 -0.6160207 -0.6662546
#> [2,]  4.3666046  4.54736123  3.91979668 -0.9061727 -0.9568867
#> [3,]  4.8039244  4.97829853  4.22707098 -0.7458986 -0.7965292
#> [4,]  5.4852919  5.63595620  4.62356929  0.9124735  0.8668808
#> [5,] -0.4941947 -0.36417212 -0.22252202  0.8633012  0.8219663
#> [6,] -0.2099115 -0.07747369  0.01644546  0.4239660  0.3808214
head(residuals(fit)[, 1:5])
#>            [,1]       [,2]       [,3]       [,4]       [,5]
#> [1,] -1.1015692 -1.2844019  0.2078734 -1.3076772 -0.1706645
#> [2,]  0.7585745  0.7729058  0.5248278 -1.0739676 -0.5882679
#> [3,] -0.6645030 -0.8994510  0.6950119 -1.1971502 -0.2566389
#> [4,] -0.4583778  0.8482623 -0.5071231 -0.8351130 -0.4816949
#> [5,]  1.9225823  1.9877675 -1.2284210 -0.5269140  1.5430460
#> [6,]  0.9198022  0.4112563  0.7287572 -0.4614778 -1.5742826
nobs(fit)
#> [1] 80
plot(fit)
```
