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
#>   ARI between the two partitions: -0.036 
#>   (near 0 means the two structures are unrelated, as is usual)
#> ===========================================================================
#> * Each stage: stage(x, "mean"), stage(x, "var")
#> * Both stages: n_clusters(), clustering(), cluster_sizes(), summary(), plot()
#> * Whole fit: fitted(), residuals()
summary(fit)
#> Mean-block stage
#> A diagonal normal-block-mean model with 3 unknown clusters.
#> ===============================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC     ICL     EBIC niter
#>        25 3       0        0 -3248.372 6496.743 6612.508 6622.63 6612.508     8
#> ===============================================================================
#> * Cluster sizes: 5, 8, 7
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ===============================================================================
#>  nb_param q n_edges sparsity    loglik deviance     BIC      ICL     EBIC niter
#>        44 2       1        0 -2177.474 4354.947 4546.37 4546.376 4547.756    26
#> ===============================================================================
#> * Cluster sizes: 13, 7
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: -0.036 
head(fitted(fit)[, 1:5])
#>            [,1]      [,2]      [,3]        [,4]       [,5]
#> [1,] -0.6596100 6.9315716 6.8072043  0.79958880  0.9216688
#> [2,]  1.1517506 2.1081501 1.9154846 -1.03696738 -0.9165999
#> [3,] -0.4370733 2.9363303 2.8033870  0.07546365  0.1970311
#> [4,]  2.3785132 3.4778653 3.2359070 -1.65618268 -1.5366254
#> [5,] -1.6880428 6.8672560 6.7768020  1.35344652  1.4761610
#> [6,]  0.9949101 0.4643493 0.2817555 -1.10903059 -0.9886173
head(residuals(fit)[, 1:5])
#>            [,1]        [,2]        [,3]      [,4]       [,5]
#> [1,]  1.0279120 -2.24111905 -0.24411778 0.8082805  3.7368154
#> [2,]  2.1507596  1.80834572 -1.10258465 0.3776728 -3.1121082
#> [3,]  3.3754533 -1.18129872 -1.42521419 1.1472688 -1.8961949
#> [4,]  0.3041356  2.09772690 -0.67355236 0.8557192  0.1278011
#> [5,] -1.3357713 -0.81085182 -0.01601528 1.5051843  1.9901385
#> [6,] -1.2254075 -0.06950638 -1.44824418 0.3060471  2.4609858
nobs(fit)
#> [1] 80
plot(fit)
```
