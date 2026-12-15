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
#>   ARI between the two partitions: 0.007 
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
#>        25 3       0        0 -2077.051 4154.102 4269.867 4270.469 4269.867
#>  niter
#>      3
#> ==========================================================================
#> * Cluster sizes: 7, 3, 10
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2062.184 4124.369 4315.792 4315.894 4317.178
#>  niter
#>     12
#> ==========================================================================
#> * Cluster sizes: 10, 10
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: 0.007 
head(fitted(fit)[, 1:5])
#>             [,1]      [,2]      [,3]        [,4]       [,5]
#> [1,]  0.29526807 0.4416204 0.1286744 -0.06459919 0.04223838
#> [2,]  0.62545680 3.3341571 0.7614346  0.56815178 0.69257984
#> [3,]  0.51220976 2.5304605 0.5965694  0.40328826 0.52448029
#> [4,] -0.08350857 1.6034065 0.7033748  0.51007225 0.67232903
#> [5,] -1.26034447 1.8413410 1.7339764  1.54059602 1.85191017
#> [6,]  0.42891275 2.2989228 0.5647462  0.37146432 0.49408827
head(residuals(fit)[, 1:5])
#>            [,1]        [,2]       [,3]        [,4]         [,5]
#> [1,]  0.1486346 -1.06888574  0.1849238 -0.16797824  0.555468591
#> [2,] -0.6833094  0.37978008  0.4000419 -1.28847998  0.050222234
#> [3,] -0.4877352 -0.20528100  0.7288355  0.05998628 -1.262780117
#> [4,] -0.3166933  0.83243030 -0.3830111 -0.06199811 -0.183208271
#> [5,] -1.3912483  1.29811260  0.5342640 -0.23949691  1.086475170
#> [6,]  0.2290961  0.01712379  0.1956452 -0.34262172  0.005175904
nobs(fit)
#> [1] 80
plot(fit)
```
