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
#>   ARI between the two partitions: 0.38 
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
#>        25 3       0        0 -2362.206 4724.411 4840.177 4840.177 4840.177
#>  niter
#>      3
#> ==========================================================================
#> * Cluster sizes: 9, 6, 5
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2149.396 4298.793 4490.216 4490.223 4491.602
#>  niter
#>      8
#> ==========================================================================
#> * Cluster sizes: 11, 9
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: 0.38 
head(fitted(fit)[, 1:5])
#>            [,1]     [,2]       [,3]     [,4]     [,5]
#> [1,]  0.8510904 1.757777  0.9807954 3.083157 3.109594
#> [2,] -0.3442262 1.533613 -0.1342158 2.392507 2.295332
#> [3,] -0.8998307 1.076008 -0.6551924 1.443954 1.284629
#> [4,]  0.9962825 2.400079  1.1207267 4.247552 4.292374
#> [5,]  0.6631172 1.510807  0.8052009 2.676420 2.712683
#> [6,] -0.6595904 3.146820 -0.4175470 5.070020 4.917198
head(residuals(fit)[, 1:5])
#>             [,1]        [,2]       [,3]        [,4]        [,5]
#> [1,]  1.35138484  1.79911087  0.4086825  0.61112087 -0.61376776
#> [2,] -0.75661886 -0.71915201 -0.8411108  1.14266483  0.04417036
#> [3,] -0.65151220 -0.13341185 -0.9933130  0.61001873  0.07039561
#> [4,]  1.27075466  0.25477384  1.5304699 -0.06758091  1.48689281
#> [5,] -0.88898064  0.09636127  0.9408894 -0.69638777  0.99355902
#> [6,] -0.05124361 -0.66005707 -0.3284051  0.90711244  0.72130148
plot(fit)
```
